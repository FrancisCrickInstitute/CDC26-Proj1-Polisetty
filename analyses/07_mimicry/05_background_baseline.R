# =============================================================================
# 07 MIMICRY, step 5  --  what does the same metric give for ordinary proteins?
# =============================================================================
# Step 4 counts, for each case-enriched antigen, the viral proteins sharing an
# ungapped window of >= 7 residues at >= 70% identity. That number is only
# interpretable against the same count for proteins that are NOT case-enriched.
#
# Background: array proteins that are hit in the assay but not case-enriched
# (one-sided Fisher p > 0.5, |delta| < 10), drawn N_PER_CANDIDATE per candidate
# to match its length within LENGTH_TOL, and run through exactly the code of
# step 4.
#
# Inputs : results/<VERSION>/07_mimicry_robustz/12_candidate_summary.csv (step 4)
#          Hit_lists_robust_z/hits_robust_z_gt15.xlsx, data/reference/*.fasta
# Outputs: results/<VERSION>/07_mimicry_robustz/
#   20_background_per_protein.csv   windows per background protein
#   21_candidates_vs_background.csv the comparison
# Run from the project root:
#   Rscript analyses/07_mimicry/05_background_baseline.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(readxl); library(Biostrings)
})
data(PAM30, package = "pwalign")

VERSION  <- "v0"
HIT_XLSX <- file.path("Hit_lists_robust_z", "hits_robust_z_gt15.xlsx")
REF_DIR  <- file.path("data", "reference")
OUT      <- file.path("results", VERSION, "07_mimicry_robustz")

N_CASES <- 41L; N_CONTROLS <- 23L
MIN_DELTA_PCT <- 20; MIN_CASES_HIT <- 6L; MAX_CTRL_PCT <- 50
BG_MIN_P <- 0.5; BG_MAX_DELTA <- 10
N_PER_CANDIDATE <- 3L; LENGTH_TOL <- 0.15

MIN_LEN <- 7L; MIN_PID <- 70
MIN_DISTINCT_AA <- 4L; MAX_SINGLE_AA <- 0.5

SEED <- 20261112; set.seed(SEED)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# --- protein sets (same rules as step 4) -------------------------------------
per_protein <- as.data.table(read_excel(HIT_XLSX, sheet = "per_protein"))
per_spot    <- as.data.table(read_excel(HIT_XLSX, sheet = "per_spot"))
acc_map <- per_spot[!is.na(uniprot) & uniprot != "NA"]
acc_map[, `:=`(delta = pct_cases_hit - pct_controls_hit, is_iso = grepl("-", uniprot, fixed = TRUE))]
setorder(acc_map, gene, is_iso, -delta)
acc_map <- acc_map[, .(uniprot = uniprot[1]), by = gene]

CONTROL_SPOT <- paste(
  "hep ?[bc]", "ebna", "hsv", "cmv", "ebv", "influenza", "\\bigg\\b", "\\biga\\b",
  "^gst$", "^his[- ]?tag", "biotin", "empty", "buffer", "^blank", "anti-human",
  "lupus la", "\\bantigen control\\b", sep = "|")

prot <- copy(per_protein); setnames(prot, "protein", "gene")
prot <- merge(prot, acc_map, by = "gene", all.x = TRUE)
prot[, `:=`(delta = pct_cases_hit - pct_controls_hit,
            is_ctrl_spot = grepl(CONTROL_SPOT, gene, ignore.case = TRUE))]
prot[!is_ctrl_spot & !is.na(uniprot), p_fisher := mapply(function(a, c_)
  fisher.test(matrix(c(a, N_CASES - a, c_, N_CONTROLS - c_), nrow = 2),
              alternative = "greater")$p.value, n_cases_hit, n_controls_hit)]

candidates <- prot[!is_ctrl_spot & !is.na(uniprot) & delta >= MIN_DELTA_PCT &
                     n_cases_hit >= MIN_CASES_HIT & pct_controls_hit <= MAX_CTRL_PCT]
bg_pool <- prot[!is_ctrl_spot & !is.na(uniprot) & !gene %in% candidates$gene &
                  p_fisher > BG_MIN_P & abs(delta) < BG_MAX_DELTA]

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
add_seq <- function(d) {
  d[, seq_acc := fifelse(uniprot %in% human$acc, uniprot,
                 fifelse(sub("-[0-9]+$", "", uniprot) %in% human$acc,
                         sub("-[0-9]+$", "", uniprot), NA_character_))]
  d <- d[!is.na(seq_acc)]
  d[, sequence := human$seq[match(seq_acc, human$acc)]][, length := nchar(sequence)][]
}
candidates <- add_seq(candidates); bg_pool <- add_seq(bg_pool)
msg(nrow(candidates), " candidates, ", nrow(bg_pool), " background pool")

# --- length-matched background draw ------------------------------------------
picked <- character(0)
for (i in seq_len(nrow(candidates))) {
  L <- candidates$length[i]
  ok <- bg_pool[abs(length - L) <= LENGTH_TOL * L & !gene %in% picked]
  if (!nrow(ok)) next
  picked <- c(picked, ok[sample.int(nrow(ok), min(N_PER_CANDIDATE, nrow(ok))), gene])
}
bg <- bg_pool[gene %in% picked]
msg(nrow(bg), " length-matched background proteins")

vir <- unique(read_fasta(file.path(REF_DIR, "viral_human_host_reviewed.fasta")), by = "seq")
std <- function(s) gsub("[UOJ]", "X", s)
vir_set <- AAStringSet(std(vir$seq))

complexity_ok <- function(pep) {
  ch <- strsplit(pep, "", fixed = TRUE)
  vapply(ch, function(x) length(unique(x)), 1L) >= MIN_DISTINCT_AA &
    vapply(ch, function(x) max(table(x)) / length(x), 1) <= MAX_SINGLE_AA
}
count_windows <- function(s) {
  pa <- pwalign::pairwiseAlignment(vir_set, AAString(std(s)), type = "local",
                                   substitutionMatrix = PAM30,
                                   gapOpening = 1000, gapExtension = 1000)
  hp  <- as.character(pwalign::subject(pa))
  len <- nchar(hp); pid <- pwalign::pid(pa); sc <- pwalign::score(pa)
  keep <- len >= MIN_LEN & pid >= MIN_PID
  if (!any(keep)) return(list(n = 0L, n_complex = 0L, best = NA_real_))
  cx <- complexity_ok(hp[keep])
  list(n = sum(keep), n_complex = sum(cx), best = if (any(cx)) max(sc[keep][cx]) else NA_real_)
}

res <- rbindlist(lapply(seq_len(nrow(bg)), function(i) {
  r <- count_windows(bg$sequence[i])
  msg("  bg ", i, "/", nrow(bg), " ", bg$gene[i], " (", bg$length[i], " aa): ",
      r$n, " windows, ", r$n_complex, " complex")
  data.table(gene = bg$gene[i], uniprot = bg$uniprot[i], length = bg$length[i],
             n_windows = r$n, n_windows_complex = r$n_complex, best_score_complex = r$best)
}))
res[, windows_per_100aa := 100 * n_windows_complex / length]
fwrite(res, file.path(OUT, "20_background_per_protein.csv"))

# --- comparison --------------------------------------------------------------
cand <- fread(file.path(OUT, "12_candidate_summary.csv"))
cmp <- data.table(
  set = c("candidate", "background"),
  n_proteins = c(nrow(cand), nrow(res)),
  median_length = c(median(cand$length), median(res$length)),
  median_windows_per_100aa = c(median(cand$windows_per_100aa), median(res$windows_per_100aa)),
  mean_windows_per_100aa = c(mean(cand$windows_per_100aa), mean(res$windows_per_100aa)),
  median_best_score = c(median(cand$best_score_complex, na.rm = TRUE),
                        median(res$best_score_complex, na.rm = TRUE)))
w1 <- wilcox.test(cand$windows_per_100aa, res$windows_per_100aa, alternative = "greater")
w2 <- wilcox.test(cand$best_score_complex, res$best_score_complex, alternative = "greater")
cmp[, `:=`(p_windows_per_100aa = c(w1$p.value, NA), p_best_score = c(w2$p.value, NA))]
fwrite(cmp, file.path(OUT, "21_candidates_vs_background.csv"))
print(cmp)
msg("Done.")
