# =============================================================================
# 07 MIMICRY, step 4  --  per-candidate, per-virus similarity profile
# =============================================================================
# For each case-enriched antigen (robust z > 15), how much does it resemble
# the proteins of each human-infecting virus?
#
# Metric: the best UNGAPPED local alignment (Smith-Waterman, PAM30, gaps
# forbidden) between the candidate and each viral protein, kept when it is
# >= MIN_LEN residues long at >= MIN_PID % identity. This is the blastp-short
# criterion used in the epitope-mimicry literature. PAM30 penalises mismatches
# hard, so the optimal local alignment is a short high-identity window rather
# than a long weak one -- unlike a BLOSUM62 score, which simply ranks viral
# proteins by length.
#
# Low complexity is scored, not silently dropped: an acidic or serine run in a
# human protein will match glutamate or serine runs in many viral proteins
# without meaning anything. A window is flagged when the human peptide has
# fewer than MIN_DISTINCT_AA different residues or is more than MAX_SINGLE_AA
# one residue. Both the all-windows and complexity-filtered counts are
# reported per virus.
#
# Strains are collapsed to one virus: UniProt lists "Human cytomegalovirus
# (strain Merlin)" and "(strain AD169)" separately, which would otherwise put
# the same virus on several rows of any ranking.
#
# Inputs : Hit_lists_robust_z/hits_robust_z_gt15.xlsx
#          data/reference/*.fasta   (analyses/07_mimicry/01_download_sequences.R)
# Outputs: results/<VERSION>/07_mimicry_robustz/
#   10_candidate_virus.csv   one row per candidate x virus (the main table)
#   11_windows.csv           every kept window, with both peptides
#   12_candidate_summary.csv one row per candidate
# Run from the project root:
#   Rscript analyses/07_mimicry/04_candidate_virus_similarity.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(Biostrings)
})
data(PAM30, package = "pwalign")

VERSION  <- "v0"
HIT_XLSX <- file.path("Hit_lists_robust_z", "hits_robust_z_gt15.xlsx")
REF_DIR  <- file.path("data", "reference")
OUT      <- file.path("results", VERSION, "07_mimicry_robustz")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N_CASES    <- 41L
N_CONTROLS <- 23L

# --- candidate selection (same rule as step 3) -------------------------------
MIN_DELTA_PCT <- 20
MIN_CASES_HIT <- 6L
MAX_CTRL_PCT  <- 50

# --- window criteria ---------------------------------------------------------
# Overridable from the shell so the loose and the tight run can coexist:
#   MIN_LEN=9 MIN_PID=80 Rscript analyses/07_mimicry/04_candidate_virus_similarity.R
# Output file names carry the threshold, so no run overwrites another.
MIN_LEN         <- as.integer(Sys.getenv("MIN_LEN", "7"))
MIN_PID         <- as.numeric(Sys.getenv("MIN_PID", "70"))
MIN_DISTINCT_AA <- 4L     # complexity flag
MAX_SINGLE_AA   <- 0.5
TAG <- sprintf("_len%d_pid%g", MIN_LEN, MIN_PID)

SEED <- 20261112
set.seed(SEED)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# =============================================================================
# 1. Candidates
# =============================================================================
per_protein <- as.data.table(read_excel(HIT_XLSX, sheet = "per_protein"))
per_spot    <- as.data.table(read_excel(HIT_XLSX, sheet = "per_spot"))

acc_map <- per_spot[!is.na(uniprot) & uniprot != "NA"]
acc_map[, `:=`(delta = pct_cases_hit - pct_controls_hit,
               is_isoform = grepl("-", uniprot, fixed = TRUE))]
setorder(acc_map, gene, is_isoform, -delta)
acc_map <- acc_map[, .(uniprot = uniprot[1]), by = gene]

# HuProt spots that are not human autoantigens: a viral antigen spot would
# trivially "resemble" a viral protein.
CONTROL_SPOT <- paste(
  "hep ?[bc]", "ebna", "hsv", "cmv", "ebv", "influenza", "\\bigg\\b", "\\biga\\b",
  "^gst$", "^his[- ]?tag", "biotin", "empty", "buffer", "^blank", "anti-human",
  "lupus la", "\\bantigen control\\b", sep = "|")

prot <- copy(per_protein)
setnames(prot, "protein", "gene")
prot <- merge(prot, acc_map, by = "gene", all.x = TRUE)
prot[, `:=`(delta = pct_cases_hit - pct_controls_hit,
            is_ctrl_spot = grepl(CONTROL_SPOT, gene, ignore.case = TRUE))]
prot[!is_ctrl_spot & !is.na(uniprot), p_fisher := mapply(function(a, c_)
  fisher.test(matrix(c(a, N_CASES - a, c_, N_CONTROLS - c_), nrow = 2),
              alternative = "greater")$p.value, n_cases_hit, n_controls_hit)]

candidates <- prot[!is_ctrl_spot & !is.na(uniprot) & delta >= MIN_DELTA_PCT &
                     n_cases_hit >= MIN_CASES_HIT & pct_controls_hit <= MAX_CTRL_PCT]
setorder(candidates, -delta)
msg(nrow(candidates), " candidates")

# =============================================================================
# 2. Sequences
# =============================================================================
read_fasta <- function(f) {
  s <- readAAStringSet(f); h <- names(s)
  data.table(acc  = sub("^[a-z]+[|]([^|]+)[|].*$", "\\1", h),
             name = sub("^[a-z]+[|][^|]+[|](\\S+).*$", "\\1", h),
             os   = sub("^.*OS=(.*?) (OX|GN|PE|SV)=.*$", "\\1", h, perl = TRUE),
             seq  = as.character(s))
}
human <- unique(rbind(read_fasta(file.path(REF_DIR, "human_reviewed_isoforms.fasta")),
                      read_fasta(file.path(REF_DIR, "human_array_extra.fasta"))), by = "acc")
candidates[, seq_acc := fifelse(uniprot %in% human$acc, uniprot,
                        fifelse(sub("-[0-9]+$", "", uniprot) %in% human$acc,
                                sub("-[0-9]+$", "", uniprot), NA_character_))]
if (any(is.na(candidates$seq_acc)))
  msg("  no sequence for: ", paste(candidates[is.na(seq_acc), gene], collapse = ", "))
candidates <- candidates[!is.na(seq_acc)]
candidates[, sequence := human$seq[match(seq_acc, human$acc)]]
candidates[, length := nchar(sequence)]

vir <- unique(read_fasta(file.path(REF_DIR, "viral_human_host_reviewed.fasta")), by = "seq")

# Collapse strains / isolates / serotypes to one virus name
collapse_strain <- function(os) {
  v <- sub("\\s*\\((strain|isolate|serotype|subtype|genotype|type|sample)[^)]*\\)", "", os,
           perl = TRUE, ignore.case = TRUE)
  v <- sub("\\s*\\([^)]*(strain|isolate|vaccine)[^)]*\\)", "", v, perl = TRUE, ignore.case = TRUE)
  v <- sub("\\s+(genotype|serotype|subtype|type)\\s+\\S+.*$", "", v, perl = TRUE, ignore.case = TRUE)
  v <- sub("\\s*\\([^)]*\\)\\s*$", "", v, perl = TRUE)
  trimws(v)
}
vir[, virus := collapse_strain(os)]
msg(nrow(vir), " distinct viral proteins, ", uniqueN(vir$os), " UniProt OS names collapsed to ",
    uniqueN(vir$virus), " viruses")

# =============================================================================
# 3. Best ungapped PAM30 window, candidate x viral protein
# =============================================================================
std <- function(s) gsub("[UOJ]", "X", s)      # BLOSUM/PAM have no U, O or J
vir_set <- AAStringSet(std(vir$seq))

complexity_ok <- function(pep) {
  ch <- strsplit(pep, "", fixed = TRUE)
  n_distinct <- vapply(ch, function(x) length(unique(x)), 1L)
  max_frac   <- vapply(ch, function(x) max(table(x)) / length(x), 1)
  n_distinct >= MIN_DISTINCT_AA & max_frac <= MAX_SINGLE_AA
}

windows <- vector("list", nrow(candidates))
for (i in seq_len(nrow(candidates))) {
  t0 <- Sys.time()
  pa <- pwalign::pairwiseAlignment(
    vir_set, AAString(std(candidates$sequence[i])), type = "local",
    substitutionMatrix = PAM30, gapOpening = 1000, gapExtension = 1000)
  d <- data.table(
    gene = candidates$gene[i], uniprot = candidates$uniprot[i],
    viral_acc = vir$acc, viral_name = vir$name, virus = vir$virus,
    score = pwalign::score(pa),
    viral_pep = as.character(pwalign::pattern(pa)),
    human_pep = as.character(pwalign::subject(pa)),
    pid = pwalign::pid(pa),
    human_start = start(pwalign::subject(pa)))
  d[, len := nchar(human_pep)]
  d <- d[len >= MIN_LEN & pid >= MIN_PID]
  # always create the column, so a candidate with no windows still binds
  d[, complex := if (.N) complexity_ok(human_pep) else logical(0)]
  windows[[i]] <- d
  msg("  ", candidates$gene[i], " (", candidates$length[i], " aa): ", nrow(d),
      " windows, ", if (nrow(d)) sum(d$complex) else 0, " of them complex  [",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s]")
}
windows <- rbindlist(windows)
setorder(windows, gene, -score)
fwrite(windows, file.path(OUT, paste0("11_windows", TAG, ".csv")))

# =============================================================================
# 4. One row per candidate x virus
# =============================================================================
cand_virus <- windows[, .(
  n_viral_proteins    = uniqueN(viral_acc),
  n_windows_complex   = sum(complex),
  best_score          = max(score),
  best_len            = len[which.max(score)],
  best_pid            = pid[which.max(score)],
  best_viral_protein  = viral_name[which.max(score)],
  best_human_pep      = human_pep[which.max(score)],
  best_viral_pep      = viral_pep[which.max(score)],
  best_score_complex  = if (any(complex)) max(score[complex]) else NA_real_,
  best_human_pep_complex = if (any(complex)) human_pep[complex][which.max(score[complex])] else NA_character_,
  best_viral_pep_complex = if (any(complex)) viral_pep[complex][which.max(score[complex])] else NA_character_,
  best_viral_protein_complex = if (any(complex)) viral_name[complex][which.max(score[complex])] else NA_character_
), by = .(gene, uniprot, virus)]

# viral proteins available per virus, so a big virus is not confused with a similar one
vir_n <- vir[, .(n_proteins_in_virus = .N, virus_residues = sum(nchar(seq))), by = virus]
cand_virus <- merge(cand_virus, vir_n, by = "virus", all.x = TRUE)
cand_virus[, frac_proteins_hit := n_viral_proteins / n_proteins_in_virus]
setorder(cand_virus, gene, -best_score_complex, -best_score, na.last = TRUE)
fwrite(cand_virus, file.path(OUT, paste0("10_candidate_virus", TAG, ".csv")))

# =============================================================================
# 5. One row per candidate
# =============================================================================
cand_summary <- windows[, .(
  n_windows         = .N,
  n_windows_complex = sum(complex),
  n_viruses         = uniqueN(virus),
  n_viruses_complex = uniqueN(virus[complex]),
  best_score        = max(score),
  best_score_complex = if (any(complex)) max(score[complex]) else NA_real_,
  top_virus_complex = if (any(complex)) virus[complex][which.max(score[complex])] else NA_character_,
  top_human_pep     = if (any(complex)) human_pep[complex][which.max(score[complex])] else NA_character_,
  top_viral_pep     = if (any(complex)) viral_pep[complex][which.max(score[complex])] else NA_character_
), by = .(gene, uniprot)]
# all.y: a candidate with NO window must stay in the table as a zero, not
# vanish -- dropping it would bias every downstream mean upwards.
cand_summary <- merge(
  cand_summary,
  candidates[, .(gene, length, n_cases_hit, n_controls_hit, delta, p_fisher)],
  by = "gene", all.y = TRUE)
for (v in c("n_windows", "n_windows_complex", "n_viruses", "n_viruses_complex"))
  set(cand_summary, which(is.na(cand_summary[[v]])), v, 0L)
cand_summary[, windows_per_100aa := 100 * n_windows_complex / length]
setorder(cand_summary, -best_score_complex)
fwrite(cand_summary, file.path(OUT, paste0("12_candidate_summary", TAG, ".csv")))

print(cand_summary[, .(gene, length, n_cases_hit, n_controls_hit, delta,
                       n_windows, n_windows_complex, per_100aa = round(windows_per_100aa, 2),
                       n_viruses_complex, best_score_complex,
                       top_virus_complex = substr(top_virus_complex, 1, 32),
                       top_human_pep, top_viral_pep)])

msg("Done. Outputs in ", normalizePath(OUT))
