# Hit calling by median absolute deviation (MAD)
#
# Rule (does not use group labels):
#   For each spot, robust z = (x - median over all samples) / MAD over all samples.
#   A sample is a hit on a spot when robust z > Z_CUT (one-sided, high only).
#   MAD uses R's default scaling (constant = 1.4826), so it is comparable to an SD.
#   A floor on the MAD stops near-constant spots from producing huge z values.
#
# Group labels are only used AFTER hits are called, to compare cases and controls:
#   - per sample: number of hits per person, by group (Wilcoxon, case vs control)
#   - per spot:   fraction of cases vs controls that are hits (Fisher, BH-adjusted)
#   Samples in neither group get hits called but are reported as their own group.
#
# Outputs go to results/<version>/04_hit_rule/

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- Settings ---------------------------------------------------------------
version <- "v0"
data_dir <- file.path("data/clean", version)
if (!dir.exists(data_dir)) data_dir <- version   # fallback: cleaned CSVs kept at the repo root
out_dir <- file.path("results", version, "04_hit_rule")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

Z_CUT <- 3                       # hit if robust z > Z_CUT
Z_SENSITIVITY <- c(2, 3, 4, 5)   # other cut-offs reported for comparison
MAD_FLOOR <- 0.1                 # minimum MAD, in log2 units
MIN_HITS_FOR_TEST <- 3           # only test spots hit in at least this many samples
N_LABELS_PER_SAMPLE <- 2         # top hits labelled per sample in the per-sample plot
SEED <- 20261111                 # only used for jitter and label placement in the plots
set.seed(SEED)

# ---- Load -------------------------------------------------------------------
samples <- read_csv(file.path(data_dir, "samples.csv"),
                    col_types = cols(sample_id = "c", .default = "?"),
                    show_col_types = FALSE)
log2 <- read_csv(file.path(data_dir, "log2_mfi.csv"),
                 col_types = cols(spot_id = "c", .default = "d"))
spots <- read_csv(file.path(data_dir, "spots.csv"), show_col_types = FALSE)

stopifnot(identical(colnames(log2)[-1], samples$sample_id))

mat <- as.matrix(log2[, -1])
rownames(mat) <- log2$spot_id

samples <- samples |>
  mutate(group3 = case_when(group == "case" ~ "case",
                            group == "control" ~ "control",
                            TRUE ~ "other"))

# ---- Robust z per spot (all samples, no labels) -----------------------------
spot_median <- apply(mat, 1, median, na.rm = TRUE)
spot_mad_raw <- apply(mat, 1, mad, na.rm = TRUE)
spot_mad <- pmax(spot_mad_raw, MAD_FLOOR)

z <- (mat - spot_median) / spot_mad
hits <- z > Z_CUT
hits[is.na(hits)] <- FALSE

cat(sprintf("Spots: %d, samples: %d\n", nrow(mat), ncol(mat)))
cat(sprintf("Spots with MAD below floor (%.2f): %d\n", MAD_FLOOR, sum(spot_mad_raw < MAD_FLOOR, na.rm = TRUE)))
cat(sprintf("Hits at z > %g: %d (%.2f%% of readings)\n", Z_CUT, sum(hits), 100 * mean(hits)))

# ---- Hit list (long format) -------------------------------------------------
hit_idx <- which(hits, arr.ind = TRUE)
hit_list <- tibble(
  spot_id = rownames(mat)[hit_idx[, "row"]],
  sample_id = colnames(mat)[hit_idx[, "col"]],
  log2_mfi = mat[hit_idx],
  spot_median = spot_median[hit_idx[, "row"]],
  spot_mad = spot_mad[hit_idx[, "row"]],
  robust_z = z[hit_idx]
) |>
  left_join(select(spots, spot_id, gene, uniprot, clone), by = "spot_id") |>
  left_join(select(samples, sample_id, group = group3), by = "sample_id") |>
  arrange(spot_id, desc(robust_z))
write_csv(hit_list, file.path(out_dir, "mad_hit_list.csv"))

# Full robust z matrix, for downstream goals that want a different cut-off
write_csv(as_tibble(z, rownames = "spot_id"), file.path(out_dir, "mad_robust_z.csv"))

# ---- Sensitivity to the cut-off ---------------------------------------------
sensitivity <- lapply(Z_SENSITIVITY, function(k) {
  h <- z > k
  h[is.na(h)] <- FALSE
  per_sample <- colSums(h)
  tibble(z_cut = k,
         n_hits = sum(h),
         n_spots_with_any_hit = sum(rowSums(h) > 0),
         median_hits_case = median(per_sample[samples$group3 == "case"]),
         median_hits_control = median(per_sample[samples$group3 == "control"]),
         median_hits_other = median(per_sample[samples$group3 == "other"]))
}) |> bind_rows()
write_csv(sensitivity, file.path(out_dir, "mad_sensitivity.csv"))
print(sensitivity)

# ---- Compare groups: hits per sample ----------------------------------------
per_sample <- samples |>
  select(sample_id, group = group3) |>
  mutate(n_hits = colSums(hits)[sample_id])
write_csv(per_sample, file.path(out_dir, "mad_hits_per_sample.csv"))

w <- wilcox.test(n_hits ~ group, data = filter(per_sample, group != "other"), exact = FALSE)
cat(sprintf("Hits per sample, case vs control: Wilcoxon p = %.3g\n", w$p.value))

group_colours <- c(case = "#D55E00", control = "#0072B2", other = "#009E73")
sample_order <- per_sample |> arrange(group, n_hits) |> pull(sample_id)

# Panel A: robust z per sample. Boxes summarise all spots (whiskers 1st-99th
# percentile), points are the hits, labels are the top hits per sample.
z_summary <- tibble(
  sample_id = colnames(z),
  q01 = apply(z, 2, quantile, 0.01, na.rm = TRUE),
  q25 = apply(z, 2, quantile, 0.25, na.rm = TRUE),
  q50 = apply(z, 2, quantile, 0.50, na.rm = TRUE),
  q75 = apply(z, 2, quantile, 0.75, na.rm = TRUE),
  q99 = apply(z, 2, quantile, 0.99, na.rm = TRUE)
) |>
  left_join(per_sample, by = "sample_id") |>
  mutate(sample_id = factor(sample_id, levels = sample_order))
write_csv(z_summary, file.path(out_dir, "mad_hits_per_sample_zsummary.csv"))

hit_points <- hit_list |> mutate(sample_id = factor(sample_id, levels = sample_order))
hit_labels <- hit_points |>
  group_by(sample_id) |>
  slice_max(robust_z, n = N_LABELS_PER_SAMPLE, with_ties = FALSE) |>
  ungroup() |>
  mutate(label = coalesce(gene, spot_id))
write_csv(hit_labels, file.path(out_dir, "mad_hits_per_sample_labels.csv"))

p_z <- ggplot() +
  geom_boxplot(data = z_summary,
               aes(x = sample_id, ymin = q01, lower = q25, middle = q50, upper = q75, ymax = q99,
                   colour = group),
               stat = "identity", fill = NA, linewidth = 0.3, width = 0.6) +
  geom_point(data = hit_points, aes(sample_id, robust_z, colour = group),
             position = position_jitter(width = 0.2, height = 0), size = 0.5, alpha = 0.3) +
  geom_hline(yintercept = Z_CUT, linetype = "dashed", colour = "grey20") +
  annotate("text", x = 0.5, y = Z_CUT, label = sprintf("z = %g", Z_CUT),
           hjust = 0, vjust = -0.4, size = 3, colour = "grey20") +
  ggrepel::geom_text_repel(data = hit_labels, aes(sample_id, robust_z, label = label, colour = group),
                           size = 2.2, fontface = "italic", max.overlaps = Inf,
                           segment.size = 0.2, min.segment.length = 0, seed = SEED,
                           show.legend = FALSE) +
  scale_colour_manual(values = group_colours, name = NULL) +
  scale_y_continuous(trans = "pseudo_log", breaks = c(-5, 0, 3, 10, 30, 100)) +
  labs(x = "Sample", y = "Robust z (pseudo-log scale)",
       title = sprintf("Robust z per sample; hits are points above z = %g", Z_CUT),
       subtitle = sprintf("Labels: top %d hits per sample", N_LABELS_PER_SAMPLE)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6),
        panel.grid.major.x = element_blank(), legend.position = "top")

# Panel B: number of hits per sample by group
p_n <- ggplot(per_sample, aes(group, n_hits, colour = group)) +
  geom_boxplot(outlier.shape = NA, fill = NA) +
  geom_jitter(width = 0.15, height = 0, alpha = 0.7) +
  scale_colour_manual(values = group_colours, guide = "none") +
  labs(x = NULL, y = sprintf("Hits per sample (robust z > %g)", Z_CUT),
       subtitle = sprintf("Case vs control\nWilcoxon p = %.3g", w$p.value)) +
  theme_bw()

p_sample <- patchwork::wrap_plots(p_z, p_n, widths = c(5, 1)) +
  patchwork::plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "mad_hits_per_sample.pdf"), p_sample, width = 18, height = 7)

# ---- Compare groups: per spot -----------------------------------------------
is_case <- samples$group3 == "case"
is_ctrl <- samples$group3 == "control"
is_other <- samples$group3 == "other"

per_spot <- tibble(
  spot_id = rownames(mat),
  spot_median = spot_median,
  spot_mad = spot_mad,
  n_hit_case = rowSums(hits[, is_case, drop = FALSE]),
  n_hit_control = rowSums(hits[, is_ctrl, drop = FALSE]),
  n_hit_other = rowSums(hits[, is_other, drop = FALSE])
) |>
  mutate(frac_case = n_hit_case / sum(is_case),
         frac_control = n_hit_control / sum(is_ctrl),
         frac_other = n_hit_other / sum(is_other))

tested <- per_spot$n_hit_case + per_spot$n_hit_control >= MIN_HITS_FOR_TEST
per_spot$fisher_p <- NA_real_
per_spot$fisher_p[tested] <- vapply(which(tested), function(i) {
  a <- per_spot$n_hit_case[i]; b <- per_spot$n_hit_control[i]
  fisher.test(matrix(c(a, sum(is_case) - a, b, sum(is_ctrl) - b), 2),
              alternative = "greater")$p.value
}, numeric(1))
per_spot$fisher_padj <- p.adjust(per_spot$fisher_p, method = "BH")

per_spot <- per_spot |>
  left_join(select(spots, spot_id, gene, uniprot, clone), by = "spot_id") |>
  relocate(gene, uniprot, clone, .after = spot_id) |>
  arrange(fisher_p, desc(frac_case - frac_control))
write_csv(per_spot, file.path(out_dir, "mad_hits_per_spot.csv"))

cat(sprintf("Spots tested (>= %d hits): %d; BH-adjusted p < 0.05: %d\n",
            MIN_HITS_FOR_TEST, sum(tested), sum(per_spot$fisher_padj < 0.05, na.rm = TRUE)))

plot_spot <- filter(per_spot, n_hit_case + n_hit_control > 0)
p_spot <- ggplot(plot_spot, aes(frac_control, frac_case)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_jitter(width = 0.005, height = 0.005, alpha = 0.3, size = 0.8) +
  labs(x = "Fraction of controls that are hits", y = "Fraction of cases that are hits",
       subtitle = sprintf("Spots with at least one hit (robust z > %g)", Z_CUT)) +
  coord_equal() +
  theme_bw()
ggsave(file.path(out_dir, "mad_hit_fraction_per_spot.pdf"), p_spot, width = 5, height = 5)
write_csv(plot_spot, file.path(out_dir, "mad_hit_fraction_per_spot.csv"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
