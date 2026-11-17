# =============================================================================
# 07 MIMICRY, step 8  --  top 100 case and top 100 control hits from the
#                         RANK-BASED method (method 2 of the three-way Venn)
# =============================================================================
# Replicates method_rank_topn() from "ECNP_figures copy"/R/hit_calling.R, with
# the same tie-breaks and the same gene de-duplication, and adds the mirror
# ranking for controls.
#
# Method: rank spots within each sample (rank 1 = highest score, ties take the
# minimum rank). A spot hits a sample if it lands in that sample's top
# N_TOP_RANK. Per spot, count the cases and the controls it hit, form the
# log2 odds ratio, and rank.
#   case list     Log_Odds DESC,  then Avg_Rank_Cases ASC,    then Cases_TopN DESC
#   control list  Log_Odds ASC,   then Avg_Rank_Controls ASC, then Controls_TopN DESC
# Both fall through to spot order on the array, and both are de-duplicated to
# one spot per gene before being cut to TOP_N.
#
# NOTE ON SCORING: method 2 is invariant to the choice of z-score vs robust z.
# Ranking within a sample is unchanged by any per-sample affine rescaling, so
# the "mad", "mad_cal" and "zscore" variants give an IDENTICAL method-2 list.
# This is stated in the header of R/hit_calling_mad.R and is verified below.
#
# Input : raw_log2_mfi.csv (project root)
# Output: results/<VERSION>/07_mimicry_robustz/
#           40_rank_method_case_top100.csv
#           40_rank_method_control_top100.csv
#           41_rank_method_overlap.csv
# Run from the project root:
#   Rscript analyses/07_mimicry/08_rank_method_top100.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

VERSION  <- "v0"
RAW_FILE <- "raw_log2_mfi.csv"
OUT      <- file.path("results", VERSION, "07_mimicry_robustz")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

N_TOP_RANK  <- 100L    # per-sample top-N that defines a "hit" (HIT_N_TOP_RANK)
TOP_N       <- 100L    # length of each output list
PSEUDOCOUNT <- 0.5     # HIT_PSEUDOCOUNT
SCORE       <- "mad"   # "mad" or "zscore"; method 2 is identical either way

msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# --- load and scale per sample ----------------------------------------------
d <- utils::read.csv(RAW_FILE, stringsAsFactors = FALSE)
parts <- strsplit(as.character(d$Name), "|", fixed = TRUE)
d$Gene    <- vapply(parts, function(x) if (length(x) > 0) trimws(x[1]) else NA_character_, character(1))
d$Uniprot <- vapply(parts, function(x) if (length(x) > 1) trimws(x[2]) else NA_character_, character(1))
d$.spot   <- seq_len(nrow(d))

samp <- grep("^S_", colnames(d), value = TRUE)
case <- grep("A$", samp, value = TRUE)
ctrl <- setdiff(samp, case)
n_case <- length(case); n_ctrl <- length(ctrl)
msg(nrow(d), " spots, ", n_case, " cases, ", n_ctrl, " controls")

M <- as.matrix(d[, samp])
scale_per_sample <- function(M, score) {
  if (score == "zscore") {
    ctr <- colMeans(M, na.rm = TRUE); spr <- apply(M, 2, stats::sd,  na.rm = TRUE)
  } else {
    ctr <- apply(M, 2, stats::median, na.rm = TRUE); spr <- apply(M, 2, stats::mad, na.rm = TRUE)
  }
  sweep(sweep(M, 2, ctr, "-"), 2, spr, "/")
}
S <- scale_per_sample(M, SCORE)

# --- within-sample ranks (rank 1 = highest) ----------------------------------
rank_mat <- function(X) apply(X, 2, function(x) rank(-x, na.last = "keep", ties.method = "min"))
R  <- rank_mat(S)
RC <- R[, case, drop = FALSE]
RK <- R[, ctrl, drop = FALSE]
hit_c <- RC <= N_TOP_RANK
hit_k <- RK <= N_TOP_RANK

cases_top    <- rowSums(hit_c, na.rm = TRUE)
controls_top <- rowSums(hit_k, na.rm = TRUE)

avg_rank <- function(RR, HH, n) ifelse(n > 0, rowSums(RR * HH, na.rm = TRUE) / pmax(n, 1), NA_real_)
log_odds <- log2(((cases_top + PSEUDOCOUNT) / (n_case - cases_top + PSEUDOCOUNT)) /
                 ((controls_top + PSEUDOCOUNT) / (n_ctrl - controls_top + PSEUDOCOUNT)))

res <- data.table(
  .spot = d$.spot, ID = d$ID, Gene = d$Gene, Uniprot = d$Uniprot,
  Cases_TopN = cases_top, Controls_TopN = controls_top,
  Avg_Rank_Cases    = avg_rank(RC, hit_c, cases_top),
  Avg_Rank_Controls = avg_rank(RK, hit_k, controls_top),
  Log_Odds = log_odds)

# --- de-duplicate to one spot per gene, then cut to TOP_N --------------------
dedup_to_length <- function(df, n, gene_col = "Gene") {
  seen <- character(0); kept <- integer(0)
  for (i in seq_len(nrow(df))) {
    g <- df[[gene_col]][i]
    if (is.na(g) || g == "") kept <- c(kept, i)
    else if (!g %in% seen) { seen <- c(seen, g); kept <- c(kept, i) }
    if (length(kept) >= n) break
  }
  df[kept, , drop = FALSE]
}

case_list <- res[!is.na(Log_Odds) & Cases_TopN > 0][
  order(-Log_Odds, Avg_Rank_Cases, -Cases_TopN, .spot)]
case_list <- as.data.table(dedup_to_length(case_list, TOP_N))
case_list[, Rank := seq_len(.N)]

ctrl_list <- res[!is.na(Log_Odds) & Controls_TopN > 0][
  order(Log_Odds, Avg_Rank_Controls, -Controls_TopN, .spot)]
ctrl_list <- as.data.table(dedup_to_length(ctrl_list, TOP_N))
ctrl_list[, Rank := seq_len(.N)]

fwrite(case_list[, .(Rank, Gene, Uniprot, ID, Cases_TopN, Controls_TopN,
                     Avg_Rank_Cases, Log_Odds)],
       file.path(OUT, "40_rank_method_case_top100.csv"))
fwrite(ctrl_list[, .(Rank, Gene, Uniprot, ID, Cases_TopN, Controls_TopN,
                     Avg_Rank_Controls, Log_Odds)],
       file.path(OUT, "40_rank_method_control_top100.csv"))

# --- overlap -----------------------------------------------------------------
cg <- case_list$Gene[!is.na(case_list$Gene) & case_list$Gene != ""]
kg <- ctrl_list$Gene[!is.na(ctrl_list$Gene) & ctrl_list$Gene != ""]
shared <- intersect(cg, kg)

msg("case list: ", length(cg), " genes; control list: ", length(kg), " genes")
msg("OVERLAP: ", length(shared), " gene(s)")
if (length(shared)) {
  ov <- merge(case_list[Gene %in% shared, .(Gene, Rank_case = Rank, Cases_TopN,
                                            Controls_TopN, LogOdds_case = Log_Odds)],
              ctrl_list[Gene %in% shared, .(Gene, Rank_control = Rank)], by = "Gene")
  setorder(ov, Rank_case)
  print(ov)
  fwrite(ov, file.path(OUT, "41_rank_method_overlap.csv"))
} else {
  fwrite(data.table(Gene = character(0)), file.path(OUT, "41_rank_method_overlap.csv"))
}

cat("\n--- case list, Log_Odds range ---\n")
print(range(case_list$Log_Odds))
cat("--- control list, Log_Odds range ---\n")
print(range(ctrl_list$Log_Odds))
cat("\n--- top 20 case-enriched ---\n")
print(case_list[1:20, .(Rank, Gene, Cases_TopN, Controls_TopN, Log_Odds = round(Log_Odds, 2))])
cat("\n--- top 20 control-enriched ---\n")
print(ctrl_list[1:20, .(Rank, Gene, Cases_TopN, Controls_TopN, Log_Odds = round(Log_Odds, 2))])

# --- verify the scoring-invariance claim -------------------------------------
S2 <- scale_per_sample(M, if (SCORE == "mad") "zscore" else "mad")
R2 <- rank_mat(S2)
msg("ranks identical under the other scoring? ", identical(R, R2))
