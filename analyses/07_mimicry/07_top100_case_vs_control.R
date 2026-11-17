# =============================================================================
# 07 MIMICRY, step 7  --  viral similarity of the top 100 case hits vs the
#                         top 100 control hits
# =============================================================================
# Question: do the antigens most specifically hit in CASES resemble human-virus
# proteins more than the antigens most specifically hit in CONTROLS?
#
# Sets (from hits_robust_z_gt15.xlsx, per_protein sheet, control/tag spots and
# proteins without a sequence excluded):
#   case_top100     the 100 proteins with the largest (% cases hit - % controls hit)
#   control_top100  the 100 proteins with the largest (% controls hit - % cases hit)
#
# Similarity, per protein, against 5,869 de-duplicated human-virus proteins:
#   best ungapped local alignment (Smith-Waterman, PAM30, gaps forbidden) to
#   each viral protein, counted when >= MIN_LEN residues at >= MIN_PID identity.
#   n_windows             viral proteins with such a window
#   n_windows_complex     the same, excluding low-complexity human peptides
#   windows_per_100aa     n_windows_complex normalised by protein length
#   best_score_complex    best PAM30 score among complexity-passing windows
#   n_viruses_complex     distinct viruses (strains collapsed) reached
#
# Longer proteins get more windows for free, so windows_per_100aa is the
# primary measure and the length distributions of the two sets are reported.
# The test is a one-sided Wilcoxon rank-sum (case > control), plus the same
# test within length strata.
#
# Inputs : Hit_lists_robust_z/hits_robust_z_gt15.xlsx, data/reference/*.fasta
# Output : results/<VERSION>/07_mimicry_robustz/
#            case_vs_control_viral_similarity.xlsx
#            30_top200_windows.csv   (every window, both peptides)
# Run from the project root:
#   Rscript analyses/07_mimicry/07_top100_case_vs_control.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(readxl); library(Biostrings)
})
data(PAM30, package = "pwalign")

VERSION  <- "v0"
HIT_XLSX <- file.path("Hit_lists_robust_z", "hits_robust_z_gt15.xlsx")
REF_DIR  <- file.path("data", "reference")
OUT      <- file.path("results", VERSION, "07_mimicry_robustz")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N_TOP   <- 100L
N_CASES <- 41L; N_CONTROLS <- 23L

MIN_LEN         <- 7L
MIN_PID         <- 70
MIN_DISTINCT_AA <- 4L
MAX_SINGLE_AA   <- 0.5

SEED <- 20261112; set.seed(SEED)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# =============================================================================
# 1. The two protein sets
# =============================================================================
per_protein <- as.data.table(read_excel(HIT_XLSX, sheet = "per_protein"))
per_spot    <- as.data.table(read_excel(HIT_XLSX, sheet = "per_spot"))

acc_map <- per_spot[!is.na(uniprot) & uniprot != "NA"]
acc_map[, `:=`(d = pct_cases_hit - pct_controls_hit, is_iso = grepl("-", uniprot, fixed = TRUE))]
setorder(acc_map, gene, is_iso, -d)
acc_map <- acc_map[, .(uniprot = uniprot[1]), by = gene]

# HuProt spots that are not human autoantigens: a viral antigen spot would
# trivially resemble a viral protein and belongs in neither set.
CONTROL_SPOT <- paste(
  "hep ?[bc]", "ebna", "hsv", "cmv", "ebv", "influenza", "\\bigg\\b", "\\biga\\b",
  "^gst$", "^his[- ]?tag", "biotin", "empty", "buffer", "^blank", "anti-human",
  "lupus la", "\\bantigen control\\b", sep = "|")

prot <- copy(per_protein); setnames(prot, "protein", "gene")
prot <- merge(prot, acc_map, by = "gene", all.x = TRUE)
prot[, `:=`(delta = pct_cases_hit - pct_controls_hit,
            is_ctrl_spot = grepl(CONTROL_SPOT, gene, ignore.case = TRUE))]
prot[!is_ctrl_spot & !is.na(uniprot), p_fisher_case := mapply(function(a, c_)
  fisher.test(matrix(c(a, N_CASES - a, c_, N_CONTROLS - c_), nrow = 2),
              alternative = "greater")$p.value, n_cases_hit, n_controls_hit)]
prot[!is_ctrl_spot & !is.na(uniprot), p_fisher_ctrl := mapply(function(a, c_)
  fisher.test(matrix(c(a, N_CASES - a, c_, N_CONTROLS - c_), nrow = 2),
              alternative = "less")$p.value, n_cases_hit, n_controls_hit)]

# --- sequences ---------------------------------------------------------------
read_fasta <- function(f) {
  s <- readAAStringSet(f); h <- names(s)
  data.table(acc  = sub("^[a-z]+[|]([^|]+)[|].*$", "\\1", h),
             name = sub("^[a-z]+[|][^|]+[|](\\S+).*$", "\\1", h),
             os   = sub("^.*OS=(.*?) (OX|GN|PE|SV)=.*$", "\\1", h, perl = TRUE),
             seq  = as.character(s))
}
human <- unique(rbind(read_fasta(file.path(REF_DIR, "human_reviewed_isoforms.fasta")),
                      read_fasta(file.path(REF_DIR, "human_array_extra.fasta"))), by = "acc")

elig <- prot[!is_ctrl_spot & !is.na(uniprot)]
elig[, seq_acc := fifelse(uniprot %in% human$acc, uniprot,
                  fifelse(sub("-[0-9]+$", "", uniprot) %in% human$acc,
                          sub("-[0-9]+$", "", uniprot), NA_character_))]
elig <- elig[!is.na(seq_acc)]
elig[, sequence := human$seq[match(seq_acc, human$acc)]]
elig[, length := nchar(sequence)]
elig <- elig[length >= MIN_LEN]

case_top <- elig[order(-delta, -n_cases_hit, gene)][seq_len(N_TOP)][, set := "case_top100"]
ctrl_top <- elig[order(delta, -n_controls_hit, gene)][seq_len(N_TOP)][, set := "control_top100"]
stopifnot(length(intersect(case_top$gene, ctrl_top$gene)) == 0)
sets <- rbind(case_top, ctrl_top)
msg(nrow(sets), " proteins: ", nrow(case_top), " case-enriched, ", nrow(ctrl_top), " control-enriched")
msg("  case  delta range ", min(case_top$delta), " to ", max(case_top$delta),
    "; median length ", median(case_top$length), " aa")
msg("  ctrl  delta range ", min(ctrl_top$delta), " to ", max(ctrl_top$delta),
    "; median length ", median(ctrl_top$length), " aa")

# =============================================================================
# 2. Viral database
# =============================================================================
vir <- unique(read_fasta(file.path(REF_DIR, "viral_human_host_reviewed.fasta")), by = "seq")
collapse_strain <- function(os) {
  v <- sub("\\s*\\((strain|isolate|serotype|subtype|genotype|type|sample)[^)]*\\)", "", os,
           perl = TRUE, ignore.case = TRUE)
  v <- sub("\\s*\\([^)]*(strain|isolate|vaccine)[^)]*\\)", "", v, perl = TRUE, ignore.case = TRUE)
  v <- sub("\\s+(genotype|serotype|subtype|type)\\s+\\S+.*$", "", v, perl = TRUE, ignore.case = TRUE)
  trimws(sub("\\s*\\([^)]*\\)\\s*$", "", v, perl = TRUE))
}
vir[, virus := collapse_strain(os)]
std <- function(s) gsub("[UOJ]", "X", s)
vir_set <- AAStringSet(std(vir$seq))
msg(nrow(vir), " viral proteins, ", uniqueN(vir$virus), " viruses")

complexity_ok <- function(pep) {
  ch <- strsplit(pep, "", fixed = TRUE)
  vapply(ch, function(x) length(unique(x)), 1L) >= MIN_DISTINCT_AA &
    vapply(ch, function(x) max(table(x)) / length(x), 1) <= MAX_SINGLE_AA
}

# =============================================================================
# 3. Alignment
# =============================================================================
all_windows <- vector("list", nrow(sets))
res <- vector("list", nrow(sets))
for (i in seq_len(nrow(sets))) {
  t0 <- Sys.time()
  pa <- pwalign::pairwiseAlignment(vir_set, AAString(std(sets$sequence[i])), type = "local",
                                   substitutionMatrix = PAM30,
                                   gapOpening = 1000, gapExtension = 1000)
  hp <- as.character(pwalign::subject(pa)); vp <- as.character(pwalign::pattern(pa))
  len <- nchar(hp); pid <- pwalign::pid(pa); sc <- pwalign::score(pa)
  keep <- which(len >= MIN_LEN & pid >= MIN_PID)
  cx <- if (length(keep)) complexity_ok(hp[keep]) else logical(0)
  if (length(keep)) all_windows[[i]] <- data.table(
    gene = sets$gene[i], set = sets$set[i], virus = vir$virus[keep],
    viral_protein = vir$name[keep], viral_accession = vir$acc[keep],
    score = sc[keep], aligned_length = len[keep], pct_identity = round(pid[keep], 1),
    human_peptide = hp[keep], viral_peptide = vp[keep], low_complexity = !cx)
  res[[i]] <- data.table(
    gene = sets$gene[i], uniprot = sets$uniprot[i], set = sets$set[i],
    length = sets$length[i],
    n_cases_hit = sets$n_cases_hit[i], n_controls_hit = sets$n_controls_hit[i],
    pct_cases_hit = sets$pct_cases_hit[i], pct_controls_hit = sets$pct_controls_hit[i],
    delta = sets$delta[i], max_robust_z = sets$max_robust_z[i],
    n_windows = length(keep), n_windows_complex = sum(cx),
    n_viruses_complex = if (any(cx)) uniqueN(vir$virus[keep][cx]) else 0L,
    best_score_complex = if (any(cx)) max(sc[keep][cx]) else NA_real_,
    best_human_peptide = if (any(cx)) hp[keep][cx][which.max(sc[keep][cx])] else NA_character_,
    best_viral_peptide = if (any(cx)) vp[keep][cx][which.max(sc[keep][cx])] else NA_character_,
    best_virus = if (any(cx)) vir$virus[keep][cx][which.max(sc[keep][cx])] else NA_character_)
  if (i %% 10 == 0 || i == nrow(sets))
    msg("  ", i, "/", nrow(sets), " ", sets$gene[i], " (", sets$length[i], " aa): ",
        length(keep), " windows  [", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s]")
}
res <- rbindlist(res)
res[, windows_per_100aa := 100 * n_windows_complex / length]
all_windows <- rbindlist(all_windows)
fwrite(all_windows, file.path(OUT, "30_top200_windows.csv"))

# =============================================================================
# 4. Comparison
# =============================================================================
a <- res[set == "case_top100"]; b <- res[set == "control_top100"]
metrics <- c("windows_per_100aa", "n_windows_complex", "best_score_complex", "n_viruses_complex")
comparison <- rbindlist(lapply(metrics, function(m) {
  x <- a[[m]]; y <- b[[m]]
  w <- wilcox.test(x, y, alternative = "greater")
  data.table(metric = m,
             case_median = median(x, na.rm = TRUE), case_mean = mean(x, na.rm = TRUE),
             control_median = median(y, na.rm = TRUE), control_mean = mean(y, na.rm = TRUE),
             ratio_of_means = mean(x, na.rm = TRUE) / mean(y, na.rm = TRUE),
             p_wilcoxon_case_greater = w$p.value)
}))

# length is the obvious confounder: same test within length tertiles
res[, length_stratum := cut(length, breaks = quantile(length, c(0, 1/3, 2/3, 1)),
                            include.lowest = TRUE, labels = c("short", "medium", "long"))]
by_length <- res[, {
  x <- windows_per_100aa[set == "case_top100"]; y <- windows_per_100aa[set == "control_top100"]
  .(n_case = length(x), n_control = length(y),
    case_median = median(x), control_median = median(y),
    p_wilcoxon = if (length(x) > 2 && length(y) > 2)
      wilcox.test(x, y, alternative = "greater")$p.value else NA_real_)
}, by = length_stratum][order(length_stratum)]

length_check <- data.table(
  set = c("case_top100", "control_top100"),
  n = c(nrow(a), nrow(b)),
  median_length = c(median(a$length), median(b$length)),
  mean_length = c(mean(a$length), mean(b$length)),
  p_length_difference = c(wilcox.test(a$length, b$length)$p.value, NA))

readme <- data.frame(item = c(
  "Question", "Case set", "Control set", "Excluded",
  "Viral database", "Similarity metric", "Window kept when", "low_complexity",
  "Primary measure", "Test", "per_protein", "comparison", "by_length_stratum",
  "length_check", "Caveat 1", "Caveat 2", "Windows file", "Seed", "Source data"),
  description = c(
  "Do the antigens most specifically hit in cases resemble human-virus proteins more than the antigens most specifically hit in controls?",
  sprintf("%d proteins with the largest (%% cases hit - %% controls hit); delta %g to %g",
          nrow(a), min(a$delta), max(a$delta)),
  sprintf("%d proteins with the largest (%% controls hit - %% cases hit); delta %g to %g",
          nrow(b), min(b$delta), max(b$delta)),
  "HuProt control and tag spots, and proteins with no UniProt sequence",
  sprintf("UniProt reviewed proteins of viruses with host Homo sapiens, de-duplicated by sequence: %d proteins, %d viruses after collapsing strains",
          nrow(vir), uniqueN(vir$virus)),
  "Best ungapped local alignment (Smith-Waterman, PAM30, gaps forbidden) between the human protein and each viral protein",
  sprintf(">= %d aligned residues at >= %g%% identity", MIN_LEN, MIN_PID),
  sprintf("TRUE when the human peptide has < %d distinct residues or is > %g%% one residue; such matches are compositional, not epitope-like",
          MIN_DISTINCT_AA, 100 * MAX_SINGLE_AA),
  "windows_per_100aa: complexity-passing windows divided by protein length. Longer proteins accumulate windows for free, so raw counts are not comparable between sets.",
  "One-sided Wilcoxon rank-sum, case > control. Repeated within length tertiles.",
  sprintf("%d rows, one per protein, both sets", nrow(res)),
  "The four metrics compared between sets",
  "The same comparison within length tertiles, in case the sets differ in length",
  "Whether the two sets differ in protein length at all",
  "A threshold of >= 7 residues at >= 70% identity is permissive: most human proteins match most human viruses at it. If the two sets do not separate, that is the likely reason, and a longer window or higher identity floor should be tried before concluding anything.",
  "These are array hit rates at robust z > 15, not validated autoantibodies. No antigen in this dataset survives FDR correction individually.",
  "30_top200_windows.csv holds every window with both peptides",
  SEED, basename(HIT_XLSX)))

per_protein_out <- res[order(set, -windows_per_100aa)][, .(
  gene, uniprot, set, length, n_cases_hit, n_controls_hit,
  pct_cases_hit, pct_controls_hit, delta, max_robust_z,
  n_windows, n_windows_complex, windows_per_100aa = round(windows_per_100aa, 2),
  n_viruses_complex, best_score_complex, best_virus,
  best_human_peptide, best_viral_peptide)]

writexl::write_xlsx(
  list(README = readme,
       per_protein = as.data.frame(per_protein_out),
       comparison = as.data.frame(comparison),
       by_length_stratum = as.data.frame(by_length),
       length_check = as.data.frame(length_check)),
  file.path(OUT, "case_vs_control_viral_similarity.xlsx"))

print(comparison)
print(length_check)
print(by_length)
msg("Done -> ", file.path(OUT, "case_vs_control_viral_similarity.xlsx"))
