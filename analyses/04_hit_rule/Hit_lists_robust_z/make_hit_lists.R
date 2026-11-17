# =============================================================================
# HIT LISTS  --  every spot x sample above a robust z cut-off
# =============================================================================
# Robust z = (x - sample median) / sample MAD on the filtered raw log2 MFI
# (identical for slide_centred.csv, which only subtracts the sample median).
# For each cut-off in CUTOFFS, writes hits_robust_z_gt<cut-off>.xlsx with:
#   README       what the file contains
#   hits         one row per spot x sample with robust z > cut-off
#   per_spot     one row per spot hit at least once: cases / controls hit
#   per_protein  one row per protein (gene symbol; any of its spots counts)
# Gene names are stored as text in the .xlsx, so Excel will not turn them
# into dates.
#
# Run from the project root (CDC26-Proj1-Polisetty):
#   Rscript Hit_lists_robust_z/make_hit_lists.R
# =============================================================================

suppressPackageStartupMessages(library(dplyr))

CUTOFFS  <- c(10, 15, 20)
RAW_FILE <- "raw_log2_mfi.csv"
OUT_DIR  <- "Hit_lists_robust_z"

raw <- utils::read.csv(RAW_FILE, stringsAsFactors = FALSE, check.names = FALSE)
samp <- grep("^S_", colnames(raw), value = TRUE)
X <- as.matrix(raw[, samp])
Z <- sweep(sweep(X, 2, apply(X, 2, stats::median, na.rm = TRUE), "-"),
           2, apply(X, 2, stats::mad, na.rm = TRUE), "/")

parts <- strsplit(raw$Name, "|", fixed = TRUE)
annot <- data.frame(
  spot_id = raw$ID,
  gene    = vapply(parts, function(x) if (length(x) > 0) trimws(x[1]) else NA_character_, character(1)),
  uniprot = vapply(parts, function(x) if (length(x) > 1) trimws(x[2]) else NA_character_, character(1)),
  clone   = sub("\\..*$", "", raw$ID),
  block = raw$Block, column = raw$Column, rows = raw$Rows,
  stringsAsFactors = FALSE)
annot$protein <- ifelse(is.na(annot$gene) | annot$gene == "", annot$spot_id, annot$gene)

group   <- ifelse(grepl("A$", samp), "case", "control")
subject <- sub("A$", "", sub("^S_", "", samp))
n_case <- sum(group == "case"); n_ctrl <- sum(group == "control")

for (k in CUTOFFS) {
  idx <- which(Z > k, arr.ind = TRUE)
  hits <- data.frame(
    sample = samp[idx[, "col"]], subject = subject[idx[, "col"]], group = group[idx[, "col"]],
    annot[idx[, "row"], c("spot_id", "gene", "uniprot", "clone", "block", "column", "rows")],
    robust_z = round(Z[idx], 3), raw_log2_mfi = X[idx],
    stringsAsFactors = FALSE, row.names = NULL)
  hits$protein <- annot$protein[idx[, "row"]]
  hits <- hits[order(hits$gene, hits$spot_id, -hits$robust_z), ]

  summarise_hits <- function(df) df %>% summarise(
    n_cases_hit = n_distinct(sample[group == "case"]),
    n_controls_hit = n_distinct(sample[group == "control"]),
    pct_cases_hit = round(100 * n_cases_hit / n_case, 1),
    pct_controls_hit = round(100 * n_controls_hit / n_ctrl, 1),
    max_robust_z = max(robust_z),
    cases = paste(sort(unique(subject[group == "case"])), collapse = ", "),
    controls = paste(sort(unique(subject[group == "control"])), collapse = ", "),
    .groups = "drop")

  per_spot <- hits %>% group_by(spot_id, gene, uniprot, clone) %>% summarise_hits() %>%
    arrange(desc(n_cases_hit - n_controls_hit), desc(n_cases_hit), gene)
  per_protein <- hits %>% group_by(protein) %>%
    summarise(n_spots_hit = n_distinct(spot_id), .groups = "drop") %>%
    left_join(hits %>% group_by(protein) %>% summarise_hits(), by = "protein") %>%
    arrange(desc(n_cases_hit - n_controls_hit), desc(n_cases_hit), protein)
  hits$protein <- NULL

  readme <- data.frame(item = c(
    "Cut-off", "Score", "Data", "Samples",
    "hits", "per_spot", "per_protein", "Sort order", "Note"), description = c(
    sprintf("robust z > %g", k),
    "robust z = (log2 MFI - sample median) / sample MAD, per sample; MAD scaled by 1.4826",
    paste0(RAW_FILE, " (same robust z as slide_centred.csv)"),
    sprintf("%d cases, %d controls (case = sample name ending in A)", n_case, n_ctrl),
    sprintf("%d rows: every spot x sample above the cut-off", nrow(hits)),
    sprintf("%d spots hit in at least one sample", nrow(per_spot)),
    sprintf("%d proteins (gene symbol; a protein is hit in a sample if any of its spots is)", nrow(per_protein)),
    "per_spot and per_protein: most case-enriched first (cases hit minus controls hit)",
    "Above-cut-off values include spots that are high in most samples of both groups; use n_controls_hit to spot them."))

  f <- file.path(OUT_DIR, sprintf("hits_robust_z_gt%g.xlsx", k))
  writexl::write_xlsx(list(README = readme, hits = hits, per_spot = as.data.frame(per_spot),
                           per_protein = as.data.frame(per_protein)), f)
  cat(sprintf("robust z > %g: %d hits, %d spots, %d proteins -> %s\n",
              k, nrow(hits), nrow(per_spot), nrow(per_protein), f))
}
