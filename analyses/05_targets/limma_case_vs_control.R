# Goal 5 (targets): differential spot intensity, case vs control, with limma.
# Input: normalised + QC'd slide-centred intensities (spots x samples),
#        spots.csv (spot id -> gene name), samples.csv (sample metadata).
# Writes figures + the table behind each to results/<version>/05_targets/.
# Nothing derived from the data should be committed (see CLAUDE.md).
#
# Run:  Rscript analyses/05_targets/limma_case_vs_control.R
# DRAFT: column names below are assumptions -- check the "Settings" block first.

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(ggrepel)   # install.packages("ggrepel") if missing
})

# ---- Settings (edit here only) ---------------------------------------------
data_dir <- "data/QC Data 3"
repo_dir <- "."
out_dir  <- file.path(repo_dir, "results", "QC_Data_3", "05_targets")

# Column names (set to NULL to auto-detect the first column)
spot_id_col_intensity <- NULL        # spot id column in slide_centred.csv
spot_id_col_spots     <- "spot_id"  # spot id column in spots.csv
gene_col              <- "gene"     # gene name column in spots.csv
sample_id_col         <- "sample_id"
group_col             <- "group"

# Contrast is case - control (positive logFC = higher in case)
case_label    <- "case"
control_label <- "control"

# Optional adjustment covariates present in samples.csv, e.g. c("age", "sex", "batch").
# Rows with NA in any covariate are dropped. Empty = group only.
covariates <- character(0)

# Data are assumed already log2 and normalised. Set TRUE only if raw-scale.
apply_log2 <- FALSE

fdr_cutoff <- 0.05
lfc_cutoff <- 0          # 0 = no fold-change filter on "significant" calls
n_label    <- 15         # top spots labelled on the volcano plot
n_box      <- 12         # spots shown in the boxplot figure
box_rank_by <- "logFC"   # "logFC" (largest |log2 FC|) or "P.Value"
# With "logFC", restrict to spots passing the FDR cutoff? Otherwise the largest
# fold changes are often low-abundance, noisy spots that are not significant.
box_significant_only <- TRUE
set.seed(1)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Read ------------------------------------------------------------------
samples <- read_csv(file.path(data_dir, "samples.csv"),
                    col_types = cols(.default = col_guess(),
                                     !!sample_id_col := col_character()),
                    show_col_types = FALSE)
spots   <- read_csv(file.path(data_dir, "spots.csv"),
                    col_types = cols(.default = col_guess(),
                                     !!spot_id_col_spots := col_character()),
                    show_col_types = FALSE)
# Peek at the header to find the id column (first column unless set above)
hdr <- names(read_csv(file.path(data_dir, "slide_centred.csv"), n_max = 0,
                      show_col_types = FALSE, name_repair = "minimal"))
id_name <- hdr[1]
if (!is.null(spot_id_col_intensity)) id_name <- spot_id_col_intensity
raw <- read_csv(file.path(data_dir, "slide_centred.csv"),
                col_types = cols(.default = col_double(), !!id_name := col_character()),
                show_col_types = FALSE, name_repair = "minimal")

stopifnot(
  "samples.csv needs sample and group columns" = all(c(sample_id_col, group_col) %in% names(samples)),
  "spots.csv needs spot id and gene columns"   = all(c(spot_id_col_spots, gene_col) %in% names(spots))
)

# ---- Orient to a spots x samples matrix --------------------------------------
ids_first_col <- raw[[id_name]]
mat <- as.matrix(raw[, setdiff(names(raw), id_name)])
rownames(mat) <- ids_first_col
if (mean(colnames(mat) %in% samples[[sample_id_col]]) <
    mean(rownames(mat) %in% samples[[sample_id_col]])) {
  message("slide_centred.csv looks samples x spots; transposing.")
  mat <- t(mat)
}
message(sprintf("Matrix: %d spots x %d samples", nrow(mat), ncol(mat)))

# ---- Align samples ----------------------------------------------------------
common <- intersect(colnames(mat), samples[[sample_id_col]])
stopifnot("no sample IDs shared between intensities and samples.csv" = length(common) > 0)
if (length(common) < ncol(mat))
  warning(ncol(mat) - length(common), " intensity columns not in samples.csv; dropped")
meta <- samples %>% filter(.data[[sample_id_col]] %in% common) %>%
  slice(match(common, .data[[sample_id_col]])) %>%
  filter(.data[[group_col]] %in% c(case_label, control_label))
if (length(covariates)) meta <- meta %>% drop_na(all_of(covariates))
mat <- mat[, meta[[sample_id_col]], drop = FALSE]
if (apply_log2) mat <- log2(mat)

# Drop spots with any non-finite or zero-variance values
keep <- apply(mat, 1, function(x) all(is.finite(x)) && sd(x) > 0)
message(sprintf("Dropping %d spots with non-finite values or zero variance", sum(!keep)))
mat <- mat[keep, , drop = FALSE]

group <- factor(meta[[group_col]], levels = c(control_label, case_label))
print(table(group))
stopifnot("need >=2 samples per group" = all(table(group) >= 2))

# ---- limma -------------------------------------------------------------------
design_df <- data.frame(group = group, meta[, covariates, drop = FALSE])
design <- model.matrix(reformulate(c("0", "group", covariates)) , data = design_df)
colnames(design) <- sub("^group", "", colnames(design))
colnames(design) <- make.names(colnames(design))
cn <- make.names(c(case_label, control_label))
contrast <- makeContrasts(contrasts = paste0(cn[1], " - ", cn[2]), levels = design)

fit <- lmFit(mat, design)
fit <- contrasts.fit(fit, contrast)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)

res <- topTable(fit, number = Inf, sort.by = "P", confint = TRUE) %>%
  rownames_to_column("spot_id") %>%
  left_join(spots %>% select(spot_id = all_of(spot_id_col_spots), gene = all_of(gene_col)) %>%
              distinct(spot_id, .keep_all = TRUE), by = "spot_id") %>%
  relocate(gene, .after = spot_id) %>%
  mutate(significant = adj.P.Val < fdr_cutoff & abs(logFC) >= lfc_cutoff,
         direction = case_when(significant & logFC > 0 ~ "Up in case",
                               significant & logFC < 0 ~ "Up in control",
                               TRUE ~ "n.s."),
         label = coalesce(gene, spot_id))

write_csv(res, file.path(out_dir, "limma_case_vs_control_results.csv"))
message(sprintf("%d significant spots (FDR < %g, |logFC| >= %g)",
                sum(res$significant), fdr_cutoff, lfc_cutoff))

dir_cols <- c("Up in case" = "#D55E00", "Up in control" = "#0072B2", "n.s." = "grey70")
theme_set(theme_bw(base_size = 12))

# ---- 1. Volcano ---------------------------------------------------------------
p_volcano <- ggplot(res, aes(logFC, -log10(P.Value), colour = direction)) +
  geom_point(alpha = 0.7, size = 1.3) +
  geom_text_repel(data = slice_min(res, P.Value, n = n_label), aes(label = label),
                  size = 3, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = dir_cols) +
  labs(x = sprintf("log2 fold change (%s - %s)", case_label, control_label),
       y = expression(-log[10](p)), colour = NULL,
       title = "Case vs control", subtitle = sprintf("FDR < %g", fdr_cutoff))
ggsave(file.path(out_dir, "volcano.png"), p_volcano, width = 7, height = 6, dpi = 300)
write_csv(res %>% select(spot_id, gene, logFC, P.Value, adj.P.Val, direction),
          file.path(out_dir, "volcano_table.csv"))

# ---- 2. p-value histogram (calibration check) ----------------------------------
p_hist <- ggplot(res, aes(P.Value)) +
  geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey40", colour = "white") +
  labs(x = "raw p-value", y = "spots", title = "p-value distribution")
ggsave(file.path(out_dir, "pvalue_histogram.png"), p_hist, width = 5, height = 4, dpi = 300)

# ---- 3. Mean-difference (MA-style) plot -----------------------------------------
p_ma <- ggplot(res, aes(AveExpr, logFC, colour = direction)) +
  geom_point(alpha = 0.7, size = 1.2) +
  geom_hline(yintercept = 0, linetype = 2) +
  scale_colour_manual(values = dir_cols) +
  labs(x = "mean log2 intensity", y = "log2 fold change", colour = NULL, title = "MD plot")
ggsave(file.path(out_dir, "md_plot.png"), p_ma, width = 7, height = 5, dpi = 300)

# ---- 4. Heatmap of top spots (z-scored per spot) ---------------------------------
top <- res %>% slice_min(P.Value, n = 50) %>% pull(spot_id)
z <- t(scale(t(mat[top, , drop = FALSE])))
rownames(z) <- make.unique(res$label[match(top, res$spot_id)])
ord <- order(group)
z_long <- as_tibble(z[, ord], rownames = "spot") %>%
  pivot_longer(-spot, names_to = "sample", values_to = "z") %>%
  mutate(sample = factor(sample, levels = colnames(z)[ord]),
         spot = factor(spot, levels = rev(rownames(z))),
         group = group[match(sample, colnames(mat))])
p_heat <- ggplot(z_long, aes(sample, spot, fill = z)) +
  geom_tile() +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00",
                       limits = c(-3, 3), oob = scales::squish) +
  labs(x = NULL, y = NULL, fill = "z-score", title = "Top 50 spots by p-value") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid = element_blank())
ggsave(file.path(out_dir, "top_spots_heatmap.png"), p_heat, width = 9, height = 10, dpi = 300)
write_csv(z_long, file.path(out_dir, "top_spots_heatmap_table.csv"))

# ---- 5. Top spots boxplots (ranked by |log2 FC|) -----------------------------------
box_pool <- if (box_rank_by == "logFC" && box_significant_only) {
  filter(res, adj.P.Val < fdr_cutoff)
} else res
if (nrow(box_pool) == 0) {
  warning("No spots pass FDR < ", fdr_cutoff, "; ranking all spots for boxplots")
  box_pool <- res
}
topbox <- if (box_rank_by == "logFC") {
  slice_max(box_pool, abs(logFC), n = n_box, with_ties = FALSE)
} else slice_min(box_pool, P.Value, n = n_box, with_ties = FALSE)
topbox <- topbox %>% mutate(rank = row_number())

box_df <- as_tibble(mat[topbox$spot_id, , drop = FALSE], rownames = "spot_id") %>%
  pivot_longer(-spot_id, names_to = "sample", values_to = "intensity") %>%
  left_join(topbox %>% select(spot_id, label, logFC, adj.P.Val, rank), by = "spot_id") %>%
  mutate(group = group[match(sample, colnames(mat))],
         panel = sprintf("%s\nlog2FC=%.2f, FDR=%.2g", label, logFC, adj.P.Val),
         panel = fct_reorder(panel, rank))
p_box <- ggplot(box_df, aes(group, intensity, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.7) +
  facet_wrap(~ panel, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = setNames(c("#0072B2", "#D55E00"), c(control_label, case_label)),
                    guide = "none") +
  labs(x = NULL, y = "normalised log2 intensity",
       title = sprintf("Top %d spots by %s", n_box,
                       if (box_rank_by == "logFC") "|log2 fold change|" else "p-value"),
       subtitle = if (box_rank_by == "logFC" && box_significant_only)
         sprintf("among spots with FDR < %g", fdr_cutoff) else NULL)
ggsave(file.path(out_dir, "top_spots_boxplots.png"), p_box, width = 10, height = 8, dpi = 300)
write_csv(box_df, file.path(out_dir, "top_spots_boxplots_table.csv"))

# ---- 6. Sample PCA (sanity check for batch / outliers) ------------------------------
pca <- prcomp(t(mat), scale. = TRUE)
ve <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_df <- tibble(sample = colnames(mat), group = group,
                 PC1 = pca$x[, 1], PC2 = pca$x[, 2])
p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = group)) +
  geom_point(size = 2.5) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
       title = "Sample PCA (all analysed spots)")
ggsave(file.path(out_dir, "sample_pca.png"), p_pca, width = 6, height = 5, dpi = 300)
write_csv(pca_df, file.path(out_dir, "sample_pca_table.csv"))

message("Done. Outputs in ", out_dir)
