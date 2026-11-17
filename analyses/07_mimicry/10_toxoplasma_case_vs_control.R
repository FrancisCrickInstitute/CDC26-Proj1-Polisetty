# =============================================================================
# 07 MIMICRY, step 10  --  Toxoplasma gondii similarity:
#                          top 100 case genes vs top 100 control genes
# =============================================================================
# Question: do the antigens most specifically hit in CASES resemble Toxoplasma
# gondii proteins more than the antigens most specifically hit in CONTROLS?
#
# Gene sets come from the rank-based method (step 9): 100 case-enriched and
# 100 control-enriched genes, one spot per gene, no overlap between the sets.
# Both sets are searched against the SAME database, so database size cannot
# drive a difference between them (that confound only applies when comparing
# Toxoplasma against Theileria).
#
# Metric: best UNGAPPED local alignment (Smith-Waterman, PAM30, gaps forbidden)
# between each human protein and each Toxoplasma protein. The alignment itself
# does not depend on the threshold -- thresholds are filters applied afterwards
# -- so both are reported from one pass:
#   loose  >= 7 residues at >= 70% identity
#   tight  >= 9 residues at >= 80% identity   (pre-specified sensitivity cut)
#
# A window is flagged low-complexity when the human peptide has fewer than
# MIN_DISTINCT_AA distinct residues or is more than MAX_SINGLE_AA one residue.
#
# Longer proteins accumulate windows mechanically, so windows_per_100aa is the
# primary measure, the length distributions of both sets are reported, and the
# test is repeated within length tertiles.
#
# Inputs : results/<VERSION>/07_mimicry_robustz/42_rankmatrix_{case,control}_top100.csv
#          raw_log2_mfi.csv  (spot -> accession)
#          data/reference/{human_*,toxoplasma_gondii_me49}.fasta
# Outputs: results/<VERSION>/07_mimicry_robustz/
#            50_toxo_per_protein.csv
#            51_toxo_windows_tight.csv
#            toxoplasma_case_vs_control.xlsx
# Run from the project root:
#   Rscript analyses/07_mimicry/10_toxoplasma_case_vs_control.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(Biostrings); library(parallel)
})
data(PAM30, package = "pwalign")

VERSION  <- "v0"
OUT      <- file.path("results", VERSION, "07_mimicry_robustz")
REF_DIR  <- file.path("data", "reference")
RAW_FILE <- "raw_log2_mfi.csv"
TOXO     <- file.path(REF_DIR, "toxoplasma_gondii_me49.fasta")

LOOSE_LEN <- 7L;  LOOSE_PID <- 70
TIGHT_LEN <- 9L;  TIGHT_PID <- 80
MIN_DISTINCT_AA <- 4L
MAX_SINGLE_AA   <- 0.5

N_CORES <- as.integer(Sys.getenv("N_CORES", "8"))
SEED    <- 20261112
set.seed(SEED)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# =============================================================================
# 1. Gene sets and their sequences
# =============================================================================
cl <- fread(file.path(OUT, "42_rankmatrix_case_top100.csv"))[, set := "case_top100"]
kl <- fread(file.path(OUT, "42_rankmatrix_control_top100.csv"))[, set := "control_top100"]
sets <- rbind(cl[, .(Rank, Gene, spot_id, Cases_TopN, Controls_TopN, Log_Odds, set)],
              kl[, .(Rank, Gene, spot_id, Cases_TopN, Controls_TopN, Log_Odds, set)])
stopifnot(uniqueN(sets$Gene) == nrow(sets))

# spot_id -> UniProt accession, from the array annotation (Name = "GENE|ACC|...")
raw <- fread(RAW_FILE, select = c("ID", "Name"))
raw[, uniprot := vapply(strsplit(Name, "|", fixed = TRUE),
                        function(x) if (length(x) > 1) trimws(x[2]) else NA_character_, "")]
sets <- merge(sets, raw[, .(spot_id = ID, uniprot)], by = "spot_id", all.x = TRUE)

read_fasta <- function(f) {
  s <- readAAStringSet(f); h <- names(s)
  data.table(acc  = sub("^[a-z]+[|]([^|]+)[|].*$", "\\1", h),
             name = sub("^[a-z]+[|][^|]+[|](\\S+).*$", "\\1", h),
             seq  = as.character(s))
}
human <- unique(rbind(read_fasta(file.path(REF_DIR, "human_reviewed_isoforms.fasta")),
                      read_fasta(file.path(REF_DIR, "human_array_extra.fasta"))), by = "acc")
sets[, seq_acc := fifelse(uniprot %in% human$acc, uniprot,
                  fifelse(sub("-[0-9]+$", "", uniprot) %in% human$acc,
                          sub("-[0-9]+$", "", uniprot), NA_character_))]
dropped <- sets[is.na(seq_acc)]
if (nrow(dropped))
  msg("no sequence for ", nrow(dropped), " gene(s): ",
      paste(dropped$Gene, collapse = ", "))
sets <- sets[!is.na(seq_acc)]
sets[, sequence := human$seq[match(seq_acc, human$acc)]]
sets[, length := nchar(sequence)]
msg("with a sequence: ", sum(sets$set == "case_top100"), " case, ",
    sum(sets$set == "control_top100"), " control")

# =============================================================================
# 2. Toxoplasma database
# =============================================================================
toxo <- unique(read_fasta(TOXO), by = "seq")
std  <- function(s) gsub("[^ACDEFGHIKLMNPQRSTVWYBZX*]", "X", s)
toxo_set <- AAStringSet(std(toxo$seq))
msg(nrow(toxo), " Toxoplasma proteins, ",
    format(sum(nchar(toxo$seq)), big.mark = ","), " residues")

complexity_ok <- function(pep) {
  ch <- strsplit(pep, "", fixed = TRUE)
  vapply(ch, function(x) length(unique(x)), 1L) >= MIN_DISTINCT_AA &
    vapply(ch, function(x) max(table(x)) / length(x), 1) <= MAX_SINGLE_AA
}

# =============================================================================
# 3. Alignment, parallel over human proteins
# =============================================================================
msg("aligning ", nrow(sets), " proteins on ", N_CORES, " cores")
t0 <- Sys.time()

one_protein <- function(i) {
  pa <- pwalign::pairwiseAlignment(
    toxo_set, AAString(std(sets$sequence[i])), type = "local",
    substitutionMatrix = PAM30, gapOpening = 1000, gapExtension = 1000)
  hp <- as.character(pwalign::subject(pa)); vp <- as.character(pwalign::pattern(pa))
  len <- nchar(hp); pid <- pwalign::pid(pa); sc <- pwalign::score(pa)

  summarise <- function(keep) {
    if (!any(keep)) return(list(n = 0L, n_cx = 0L, best = NA_real_,
                                hp = NA_character_, vp = NA_character_, prot = NA_character_))
    cx <- complexity_ok(hp[keep])
    list(n = sum(keep), n_cx = sum(cx),
         best = if (any(cx)) max(sc[keep][cx]) else NA_real_,
         hp   = if (any(cx)) hp[keep][cx][which.max(sc[keep][cx])] else NA_character_,
         vp   = if (any(cx)) vp[keep][cx][which.max(sc[keep][cx])] else NA_character_,
         prot = if (any(cx)) toxo$name[keep][cx][which.max(sc[keep][cx])] else NA_character_)
  }
  loose <- summarise(len >= LOOSE_LEN & pid >= LOOSE_PID)
  tightk <- len >= TIGHT_LEN & pid >= TIGHT_PID
  tight <- summarise(tightk)

  w <- NULL
  if (any(tightk)) w <- data.table(
    Gene = sets$Gene[i], set = sets$set[i],
    toxo_protein = toxo$name[tightk], toxo_accession = toxo$acc[tightk],
    score = sc[tightk], aligned_length = len[tightk],
    pct_identity = round(pid[tightk], 1),
    human_peptide = hp[tightk], toxo_peptide = vp[tightk],
    low_complexity = !complexity_ok(hp[tightk]))

  list(
    summary = data.table(
      Gene = sets$Gene[i], uniprot = sets$uniprot[i], set = sets$set[i],
      length = sets$length[i], Cases_TopN = sets$Cases_TopN[i],
      Controls_TopN = sets$Controls_TopN[i], Log_Odds = sets$Log_Odds[i],
      n_loose = loose$n, n_loose_complex = loose$n_cx,
      n_tight = tight$n, n_tight_complex = tight$n_cx,
      best_score_loose = loose$best, best_score_tight = tight$best,
      best_human_peptide = tight$hp, best_toxo_peptide = tight$vp,
      best_toxo_protein = tight$prot),
    windows = w)
}

out <- mclapply(seq_len(nrow(sets)), one_protein, mc.cores = N_CORES)
bad <- vapply(out, inherits, TRUE, what = "try-error")
if (any(bad)) stop("alignment failed for ", sum(bad), " protein(s)")
msg("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

res <- rbindlist(lapply(out, `[[`, "summary"))
windows <- rbindlist(lapply(out, `[[`, "windows"))
res[, `:=`(loose_per_100aa = 100 * n_loose_complex / length,
           tight_per_100aa = 100 * n_tight_complex / length)]
fwrite(res[order(set, -tight_per_100aa)], file.path(OUT, "50_toxo_per_protein.csv"))
fwrite(windows[order(-score)], file.path(OUT, "51_toxo_windows_tight.csv"))

# =============================================================================
# 4. Case vs control
# =============================================================================
a <- res[set == "case_top100"]; b <- res[set == "control_top100"]
metrics <- c("tight_per_100aa", "n_tight_complex", "loose_per_100aa",
             "n_loose_complex", "best_score_tight")
comparison <- rbindlist(lapply(metrics, function(m) {
  x <- a[[m]]; y <- b[[m]]
  w <- wilcox.test(x, y, alternative = "greater")
  data.table(metric = m,
             case_median = median(x, na.rm = TRUE), case_mean = mean(x, na.rm = TRUE),
             control_median = median(y, na.rm = TRUE), control_mean = mean(y, na.rm = TRUE),
             ratio_of_means = mean(x, na.rm = TRUE) / mean(y, na.rm = TRUE),
             p_wilcoxon_case_greater = w$p.value)
}))

res[, length_stratum := cut(length, breaks = quantile(length, c(0, 1/3, 2/3, 1)),
                            include.lowest = TRUE, labels = c("short", "medium", "long"))]
by_length <- res[, {
  x <- tight_per_100aa[set == "case_top100"]; y <- tight_per_100aa[set == "control_top100"]
  .(n_case = length(x), n_control = length(y),
    case_median = median(x), control_median = median(y),
    p_wilcoxon = if (length(x) > 2 && length(y) > 2)
      wilcox.test(x, y, alternative = "greater")$p.value else NA_real_)
}, by = length_stratum][order(length_stratum)]

length_check <- data.table(
  set = c("case_top100", "control_top100"), n = c(nrow(a), nrow(b)),
  median_length = c(median(a$length), median(b$length)),
  mean_length = c(mean(a$length), mean(b$length)),
  p_length_difference = c(wilcox.test(a$length, b$length)$p.value, NA))

readme <- data.frame(item = c(
  "Question", "Case set", "Control set", "Overlap", "Database",
  "Metric", "loose", "tight", "low_complexity", "Primary measure", "Test",
  "Caveat 1", "Caveat 2", "Seed"),
  description = c(
  "Do the antigens most specifically hit in cases resemble Toxoplasma gondii proteins more than the antigens most specifically hit in controls?",
  sprintf("%d genes, rank-based method, hit in a case's top 100 and ranked by log2 odds", nrow(a)),
  sprintf("%d genes, the same method ranked the other way", nrow(b)),
  "None: the two gene sets are disjoint by construction",
  sprintf("Toxoplasma gondii ME49 reference proteome UP000001529, %d proteins, %s residues",
          nrow(toxo), format(sum(nchar(toxo$seq)), big.mark = ",")),
  "Best ungapped local alignment (Smith-Waterman, PAM30, gaps forbidden) to each Toxoplasma protein",
  sprintf(">= %d residues at >= %g%% identity", LOOSE_LEN, LOOSE_PID),
  sprintf(">= %d residues at >= %g%% identity (pre-specified sensitivity threshold)", TIGHT_LEN, TIGHT_PID),
  sprintf("TRUE when the human peptide has < %d distinct residues or is > %g%% one residue",
          MIN_DISTINCT_AA, 100 * MAX_SINGLE_AA),
  "tight_per_100aa: complexity-passing tight windows divided by protein length",
  "One-sided Wilcoxon rank-sum, case > control, repeated within length tertiles",
  "Both sets are searched against the same database, so database size cannot drive a difference. That confound applies only when comparing Toxoplasma with Theileria.",
  "The Toxoplasma proteome is unreviewed (predicted gene models), unlike the viral set. This affects both gene sets equally.",
  SEED))

writexl::write_xlsx(
  list(README = readme,
       per_protein = as.data.frame(res[order(set, -tight_per_100aa)]),
       comparison = as.data.frame(comparison),
       by_length_stratum = as.data.frame(by_length),
       length_check = as.data.frame(length_check),
       top_windows = as.data.frame(head(windows[order(-score)], 500))),
  file.path(OUT, "toxoplasma_case_vs_control.xlsx"))

print(comparison); print(length_check); print(by_length)
msg("Done -> ", file.path(OUT, "toxoplasma_case_vs_control.xlsx"))
