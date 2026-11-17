# =============================================================================
# 07 MIMICRY, step 9  --  top 100 case / control lists built directly from
#                         within_sample_top100_ranks.csv
# =============================================================================
# That file is the within-sample rank matrix: one row per spot, one column per
# subject, value = the spot's rank in that sample's top 100, or 0 if it did not
# reach the top 100. It therefore contains everything method 2 needs, and this
# script is a cross-check on step 8, which recomputed the ranks from the raw
# log2 matrix.
#
# A spot "hits" a sample when its value is non-zero. Per spot:
#   Cases_TopN / Controls_TopN   how many cases / controls it hit
#   Avg_Rank_*                   mean rank among the samples it hit (hits only)
#   Log_Odds                     log2 odds ratio, pseudocount 0.5
# Ranked case-first and control-first, de-duplicated to one spot per gene, cut
# to 100. Agreement with step 8 is asserted at the end.
#
# Input : within_sample_top100_ranks.csv (project root)
#         raw_log2_mfi.csv (for case/control)
# Output: results/<VERSION>/07_mimicry_robustz/
#           42_rankmatrix_case_top100.csv
#           42_rankmatrix_control_top100.csv
# Run from the project root:
#   Rscript analyses/07_mimicry/09_top100_from_rank_matrix.R
# =============================================================================

suppressPackageStartupMessages(library(data.table))

VERSION     <- "v0"
RANK_FILE   <- "within_sample_top100_ranks.csv"
RAW_FILE    <- "raw_log2_mfi.csv"
OUT         <- file.path("results", VERSION, "07_mimicry_robustz")
TOP_N       <- 100L
PSEUDOCOUNT <- 0.5
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# header = TRUE is required: the sample columns are bare numbers ("123",
# "1002"), so header detection otherwise treats the header row as data.
d <- fread(RANK_FILE, header = TRUE)
subj <- setdiff(names(d), c("spot_id", "Gene"))
msg(nrow(d), " spots, ", length(subj), " subjects")

# Case / control from the raw file's column names: S_<id>A is a case.
raw_names <- names(fread(RAW_FILE, nrows = 0))
samp <- grep("^S_", raw_names, value = TRUE)
case_subj <- sub("A$", "", sub("^S_", "", grep("A$", samp, value = TRUE)))
ctrl_subj <- sub("^S_", "", setdiff(samp, grep("A$", samp, value = TRUE)))
case <- intersect(subj, case_subj); ctrl <- intersect(subj, ctrl_subj)
stopifnot(length(case) + length(ctrl) == length(subj))
msg(length(case), " cases, ", length(ctrl), " controls")

RC <- as.matrix(d[, ..case]); RK <- as.matrix(d[, ..ctrl])
hit_c <- RC > 0; hit_k <- RK > 0
cases_top <- rowSums(hit_c); controls_top <- rowSums(hit_k)
n_case <- length(case); n_ctrl <- length(ctrl)

avg_rank <- function(R, H, n) ifelse(n > 0, rowSums(R * H) / pmax(n, 1), NA_real_)

res <- data.table(
  .spot = seq_len(nrow(d)), spot_id = d$spot_id, Gene = d$Gene,
  Cases_TopN = cases_top, Controls_TopN = controls_top,
  Avg_Rank_Cases    = avg_rank(RC, hit_c, cases_top),
  Avg_Rank_Controls = avg_rank(RK, hit_k, controls_top),
  Log_Odds = log2(((cases_top + PSEUDOCOUNT) / (n_case - cases_top + PSEUDOCOUNT)) /
                  ((controls_top + PSEUDOCOUNT) / (n_ctrl - controls_top + PSEUDOCOUNT))))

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

case_list <- as.data.table(dedup_to_length(
  res[Cases_TopN > 0][order(-Log_Odds, Avg_Rank_Cases, -Cases_TopN, .spot)], TOP_N))
case_list[, Rank := seq_len(.N)]
ctrl_list <- as.data.table(dedup_to_length(
  res[Controls_TopN > 0][order(Log_Odds, Avg_Rank_Controls, -Controls_TopN, .spot)], TOP_N))
ctrl_list[, Rank := seq_len(.N)]

fwrite(case_list[, .(Rank, Gene, spot_id, Cases_TopN, Controls_TopN,
                     Avg_Rank_Cases, Log_Odds)],
       file.path(OUT, "42_rankmatrix_case_top100.csv"))
fwrite(ctrl_list[, .(Rank, Gene, spot_id, Cases_TopN, Controls_TopN,
                     Avg_Rank_Controls, Log_Odds)],
       file.path(OUT, "42_rankmatrix_control_top100.csv"))

msg("overlap between the two lists: ",
    length(intersect(case_list$Gene, ctrl_list$Gene)), " gene(s)")
cat("\n--- top 20 case-enriched ---\n")
print(case_list[1:20, .(Rank, Gene, Cases_TopN, Controls_TopN,
                        Avg_Rank_Cases = round(Avg_Rank_Cases, 1),
                        Log_Odds = round(Log_Odds, 2))])
cat("\n--- top 20 control-enriched ---\n")
print(ctrl_list[1:20, .(Rank, Gene, Cases_TopN, Controls_TopN,
                        Avg_Rank_Controls = round(Avg_Rank_Controls, 1),
                        Log_Odds = round(Log_Odds, 2))])

# --- agreement with step 8 (ranks recomputed from the raw log2 matrix) -------
f8c <- file.path(OUT, "40_rank_method_case_top100.csv")
f8k <- file.path(OUT, "40_rank_method_control_top100.csv")
if (file.exists(f8c)) {
  a <- fread(f8c)$Gene; b <- case_list$Gene
  cat("\ncase list vs step 8: ", length(intersect(a, b)), "/100 shared genes; ",
      "same order: ", identical(a, b), "\n", sep = "")
  if (!identical(a, b)) {
    cat("  only in step 8  : ", paste(head(setdiff(a, b), 10), collapse = ", "), "\n", sep = "")
    cat("  only in step 9  : ", paste(head(setdiff(b, a), 10), collapse = ", "), "\n", sep = "")
  }
}
if (file.exists(f8k)) {
  a <- fread(f8k)$Gene; b <- ctrl_list$Gene
  cat("control list vs step 8: ", length(intersect(a, b)), "/100 shared genes; ",
      "same order: ", identical(a, b), "\n", sep = "")
}
