# Goal 3 (background): do control spots differ between groups?
# Noise-floor controls (BSA, Buffer) and titration curves (human IgG,
# anti-human IgG, GST), compared between groups to judge whether a shift
# in background is technical.
#
# Run from anywhere:  Rscript analyses/03_background/control_spots.R
# Writes figures + the table behind each figure to results/<version>/03_background/
# Nothing derived from the data should be committed (see CLAUDE.md).

suppressPackageStartupMessages({
  library(tidyverse)   # readr, dplyr, tidyr, ggplot2, stringr, forcats
})

# ---- Settings (edit here only) ---------------------------------------------
dataset_version <- "v0"
data_dir <- file.path("data/clean", dataset_version)
repo_dir <- "."
out_dir  <- file.path(repo_dir, "results", dataset_version, "03_background")
set.seed(1)  # only used for point jitter

# Optional: fix group order / colours once you know the labels in samples.csv.
# NULL = use the order of appearance. Example: c("Control", "Case")
group_order <- c("control", "case")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Read ------------------------------------------------------------------
# Sample IDs and sample column names are text. Never let them be parsed as numbers.
samples  <- read_csv(file.path(data_dir, "samples.csv"),
                     col_types = cols(.default = col_guess(), sample_id = col_character()),
                     show_col_types = FALSE)
controls <- read_csv(file.path(data_dir, "controls_log2_mfi.csv"),
                     col_types = cols(.default = col_double(), name = col_character()),
                     show_col_types = FALSE)

# Metadata columns of the controls table (see analyses/01_clean/clean.py);
# every other column is a sample.
meta_cols   <- intersect(c("name", "block", "column", "rows", "secondary_only_log2"),
                         names(controls))
sample_cols <- setdiff(names(controls), meta_cols)

stopifnot(
  "samples.csv needs sample_id and group columns" =
    all(c("sample_id", "group") %in% names(samples)),
  "sample columns in controls file do not match samples.csv sample_id" =
    setequal(sample_cols, samples$sample_id)
)

if (is.null(group_order)) group_order <- unique(samples$group)
samples <- samples %>% mutate(group = factor(group, levels = group_order))
group_cols <- setNames(scales::hue_pal()(length(group_order)), group_order)

# ---- Annotate control spots -------------------------------------------------
# Control names look like: "Buffer", "BSA", "human IgG 25ng/ul",
# "Anti-human IgG 6.25ng/ul", "GST 50ng/ul", "GST200n".
classify <- function(nm) {
  n <- str_to_lower(nm)
  case_when(
    n == "buffer"                      ~ "Buffer",
    n == "bsa"                         ~ "BSA",
    str_detect(n, "^anti-human igg")   ~ "Anti-human IgG",
    str_detect(n, "^human igg")        ~ "Human IgG",
    str_detect(n, "^gst")              ~ "GST",
    TRUE                               ~ NA_character_
  )
}
conc_ng_ul <- function(nm) {
  n <- str_to_lower(nm)
  conc <- as.numeric(str_extract(n, "[0-9.]+(?=\\s*ng/ul)"))
  conc[n == "gst200n"] <- 200   # GST200n = 200 ng/ul spot
  conc
}

long <- controls %>%
  mutate(spot_row = row_number(),
         control  = classify(name),
         conc     = conc_ng_ul(name)) %>%
  filter(!is.na(control)) %>%
  pivot_longer(all_of(sample_cols), names_to = "sample_id", values_to = "log2_mfi") %>%
  left_join(samples %>% select(sample_id, group), by = "sample_id")

# Report any control name that was not classified, so nothing is silently dropped.
unclassified <- controls %>% filter(is.na(classify(name))) %>% distinct(name) %>% pull(name)
message("Control names not used in these plots: ", paste(unclassified, collapse = ", "))
titr_missing <- long %>% filter(control %in% c("Human IgG", "Anti-human IgG", "GST"), is.na(conc))
if (nrow(titr_missing) > 0) warning("Titration spots with unparsed concentration: ",
                                    paste(unique(titr_missing$name), collapse = ", "))

# One value per sample and control (and concentration): median over the 20 blocks
# (and over the 4 Buffer spots per block). Block-to-block spread is kept separately.
per_sample <- long %>%
  group_by(control, conc, name, sample_id, group) %>%
  summarise(median_log2 = median(log2_mfi, na.rm = TRUE),
            iqr_blocks  = IQR(log2_mfi, na.rm = TRUE),
            n_spots     = sum(!is.na(log2_mfi)),
            .groups = "drop")

theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank()))
save_fig <- function(p, table, stem, w = 7, h = 5) {
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = w, height = h, dpi = 300)
  write_csv(table, file.path(out_dir, paste0(stem, "_table.csv")))
}

# ---- 1. Noise floor: BSA and Buffer ----------------------------------------
noise <- per_sample %>% filter(control %in% c("BSA", "Buffer"))

# Secondary-only array readings for the same spots (a no-serum reference), if present.
sec_ref <- if ("secondary_only_log2" %in% names(controls)) {
  controls %>% mutate(control = classify(name)) %>%
    filter(control %in% c("BSA", "Buffer")) %>%
    group_by(control) %>% summarise(secondary_only = median(secondary_only_log2, na.rm = TRUE),
                                    .groups = "drop")
} else NULL

p_noise <- ggplot(noise, aes(group, median_log2, colour = group, fill = group)) +
  geom_boxplot(alpha = 0.15, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, height = 0, size = 1.8, alpha = 0.8) +
  facet_wrap(~control) +
  stat_compare_means() +
  scale_colour_manual(values = group_cols) + scale_fill_manual(values = group_cols) +
  labs(x = NULL, y = "log2 MFI (median over blocks, per sample)",
       title = "Noise-floor controls by group") +
  theme(legend.position = "none")
if (!is.null(sec_ref)) {
  p_noise <- p_noise + geom_hline(data = sec_ref, aes(yintercept = secondary_only),
                                  linetype = "dashed", colour = "grey30", inherit.aes = FALSE)
}
save_fig(p_noise, noise, "noise_floor_by_group", w = 7, h = 4.5)

# BSA vs Buffer within sample: does a shift track across both negatives?
bb <- noise %>% select(sample_id, group, control, median_log2) %>%
  pivot_wider(names_from = control, values_from = median_log2)
p_bb <- ggplot(bb, aes(Buffer, BSA, colour = group)) +
  geom_point(size = 2, alpha = 0.85) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
  scale_colour_manual(values = group_cols) +
  labs(x = "Buffer (log2 MFI)", y = "BSA (log2 MFI)", colour = NULL,
       title = "BSA vs Buffer per sample")
save_fig(p_bb, bb, "bsa_vs_buffer", w = 5.5, h = 5)

# Block-level view: is the noise floor spatially uneven, and differently by group?
noise_block <- long %>% filter(control %in% c("BSA", "Buffer")) %>%
  group_by(control, block, group) %>%
  summarise(median_log2 = median(log2_mfi, na.rm = TRUE), .groups = "drop")
p_block <- ggplot(noise_block, aes(factor(block), median_log2, colour = group, group = group)) +
  geom_line(alpha = 0.8) + geom_point(size = 1.2) +
  facet_wrap(~control, ncol = 1) +
  scale_colour_manual(values = group_cols) +
  labs(x = "Array block", y = "log2 MFI (group median of sample medians per block)",
       colour = NULL, title = "Noise floor across blocks")
save_fig(p_block, noise_block, "noise_floor_by_block", w = 8, h = 6)

# ---- 2. Titration curves: human IgG, anti-human IgG, GST -------------------
titr <- per_sample %>%
  filter(control %in% c("Human IgG", "Anti-human IgG", "GST"), !is.na(conc)) %>%
  mutate(control = factor(control, levels = c("Human IgG", "Anti-human IgG", "GST")))

titr_group <- titr %>%
  group_by(control, conc, group) %>%
  summarise(med = median(median_log2), q25 = quantile(median_log2, 0.25),
            q75 = quantile(median_log2, 0.75), n = n(), .groups = "drop")

p_titr <- ggplot() +
  geom_line(data = titr, aes(conc, median_log2, group = sample_id, colour = group),
            alpha = 0.25, linewidth = 0.3) +
  geom_ribbon(data = titr_group, aes(conc, ymin = q25, ymax = q75, fill = group),
              alpha = 0.2) +
  geom_line(data = titr_group, aes(conc, med, colour = group), linewidth = 1.2) +
  geom_point(data = titr_group, aes(conc, med, colour = group), size = 2) +
  facet_wrap(~control, scales = "free_x") +
  scale_x_continuous(trans = "log2", breaks = sort(unique(titr$conc)),
                     labels = function(x) format(x, trim = TRUE, drop0trailing = TRUE)) +
  scale_colour_manual(values = group_cols) + scale_fill_manual(values = group_cols) +
  labs(x = "Printed concentration (ng/ul, log2 axis)", y = "log2 MFI",
       colour = NULL, fill = NULL,
       title = "Titration controls: thin lines = samples; thick = group median, band = IQR") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_titr, titr, "titration_curves", w = 11, h = 4.8)
write_csv(titr_group, file.path(out_dir, "titration_curves_group_summary.csv"))

# Per-sample slope of log2 MFI vs log2 concentration (dose-response gain) and
# top-of-curve value, to put the curves into one number per sample.
titr_fit <- titr %>%
  group_by(control, sample_id, group) %>%
  filter(n() >= 3) %>%
  summarise(slope = unname(coef(lm(median_log2 ~ log2(conc)))[2]),
            top   = median_log2[which.max(conc)],
            .groups = "drop") %>%
  pivot_longer(c(slope, top), names_to = "metric", values_to = "value")
p_fit <- ggplot(titr_fit, aes(group, value, colour = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, fill = NA) +
  geom_jitter(width = 0.15, height = 0, size = 1.5, alpha = 0.8) +
  facet_grid(metric ~ control, scales = "free_y") +
  scale_colour_manual(values = group_cols) +
  stat_compare_means() +
  labs(x = NULL, y = NULL, title = "Per-sample titration slope and top-of-curve signal") +
  theme(legend.position = "none")
save_fig(p_fit, titr_fit, "titration_slope_and_top", w = 9, h = 6)

# ---- 3. Group comparison of every control summary --------------------------
# Wilcoxon rank-sum per control (and concentration) between groups; BH-adjusted.
# With >2 groups, uses Kruskal-Wallis. Treat as descriptive: samples are not
# independent of batch/array run, and this does not adjust for covariates.
test_one <- function(df) {
  g <- droplevels(df$group)
  if (nlevels(g) < 2 || any(table(g) < 2)) return(tibble(p = NA_real_))
  p <- if (nlevels(g) == 2) wilcox.test(median_log2 ~ g, data = df, exact = FALSE)$p.value
       else kruskal.test(median_log2 ~ g, data = df)$p.value
  tibble(p = p)
}
effects <- per_sample %>%
  filter(!is.na(group)) %>%
  group_by(control, conc, name) %>%
  group_modify(~ {
    med <- .x %>% group_by(group) %>% summarise(m = median(median_log2), .groups = "drop")
    bind_cols(
      tibble(!!!setNames(as.list(med$m), paste0("median_", med$group))),
      tibble(diff_last_minus_first = tail(med$m, 1) - head(med$m, 1)),
      test_one(.x))
  }) %>%
  ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, method = "BH")) %>%
  arrange(p)
write_csv(effects, file.path(out_dir, "control_group_comparison.csv"))

# Forest-style plot of the group difference (last group minus first group) per control.
p_eff <- effects %>%
  mutate(label = if_else(is.na(conc), control, paste0(control, " ", conc)),
         label = fct_reorder(label, diff_last_minus_first)) %>%
  ggplot(aes(diff_last_minus_first, label, colour = p_adj_BH < 0.05)) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_point(size = 2.2) +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey40"),
                      na.value = "grey70", name = "BH q < 0.05") +
  labs(x = paste0("Difference in median log2 MFI (", tail(group_order, 1), " minus ",
                  head(group_order, 1), ")"),
       y = NULL, title = "Shift between groups, per control spot type")
save_fig(p_eff, effects, "group_shift_per_control", w = 7, h = 6)

# ---- 4. Linking the GST and Buffer shifts within each sample ---------------
# Question: are the GST shift and the Buffer shift the same sample-level
# phenomenon? If one cause (e.g. a sample-derived factor that lifts signal on
# every spot) drives both, GST and Buffer track each other from sample to
# sample, even within a group. BSA and the IgG top spot serve as specificity
# references: they did not shift between groups, so they should not track.
# Descriptive only. Pooled and within-group associations are reported
# separately because a pooled correlation can come entirely from the group split.

top_conc <- function(ctrl) max(per_sample$conc[per_sample$control == ctrl], na.rm = TRUE)
gst_top <- top_conc("GST"); igg_top <- top_conc("Human IgG"); aig_top <- top_conc("Anti-human IgG")

sample_summ <- per_sample %>%
  mutate(metric = case_when(
    control == "Buffer"                              ~ "Buffer",
    control == "BSA"                                 ~ "BSA",
    control == "GST" & conc == gst_top               ~ "GST_top",
    control == "Human IgG" & conc == igg_top         ~ "HumanIgG_top",
    control == "Anti-human IgG" & conc == aig_top    ~ "AntiHumanIgG_top",
    TRUE ~ NA_character_)) %>%
  filter(!is.na(metric)) %>%
  select(sample_id, group, metric, median_log2) %>%
  pivot_wider(names_from = metric, values_from = median_log2) %>%
  left_join(per_sample %>% filter(control == "GST") %>%
              group_by(sample_id) %>% summarise(GST_mean = mean(median_log2), .groups = "drop"),
            by = "sample_id")

# Optional: whole-array summaries per sample (5th percentile = array-wide
# background level; median) from the protein spots. Skipped if the file is absent.
use_array_summaries <- TRUE
array_file <- file.path(data_dir, "log2_mfi.csv")
if (use_array_summaries && file.exists(array_file)) {
  arr <- read_csv(array_file, col_types = cols(.default = col_double(), spot_id = col_character()),
                  show_col_types = FALSE)
  arr_cols <- setdiff(names(arr), "spot_id")
  stopifnot("log2_mfi.csv sample columns do not match samples.csv" =
              setequal(arr_cols, samples$sample_id))
  qs <- apply(as.matrix(arr[, arr_cols]), 2, quantile, probs = c(0.05, 0.5), na.rm = TRUE)
  array_summ <- tibble(sample_id = arr_cols, array_q05 = qs[1, ], array_median = qs[2, ])
  sample_summ <- sample_summ %>% left_join(array_summ, by = "sample_id")
  rm(arr)
}
write_csv(sample_summ, file.path(out_dir, "per_sample_control_summary.csv"))

metrics <- intersect(c("GST_top", "GST_mean", "Buffer", "BSA", "HumanIgG_top",
                       "AntiHumanIgG_top", "array_q05", "array_median"), names(sample_summ))

# 4a. Main picture: GST vs Buffer, one point per sample; the most extreme
# samples on either axis are labelled with their sample ID.
lab <- sample_summ %>%
  mutate(z = pmax(abs(scale(GST_top)[, 1]), abs(scale(Buffer)[, 1]))) %>%
  slice_max(z, n = 6, with_ties = FALSE)
p_link <- ggplot(sample_summ, aes(GST_top, Buffer, colour = group)) +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = FALSE, colour = "grey40",
              linetype = "dashed", linewidth = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.9) +
  geom_point(size = 2.2, alpha = 0.85) +
  geom_text(data = lab, aes(label = sample_id), size = 2.6, vjust = -0.8,
            show.legend = FALSE, check_overlap = TRUE) +
  scale_colour_manual(values = group_cols) +
  labs(x = paste0("GST ", gst_top, " ng/ul (log2 MFI, per-sample median)"),
       y = "Buffer (log2 MFI, per-sample median)", colour = NULL,
       title = "GST vs Buffer per sample",
       subtitle = "Coloured lines: fit within group. Dashed grey: pooled fit.")
save_fig(p_link, sample_summ, "link_gst_vs_buffer", w = 6.5, h = 5.5)

# 4b. Same comparison against reference controls and array-wide background.
pairs <- list(c("GST_top", "Buffer"), c("GST_top", "BSA"), c("Buffer", "BSA"),
              c("GST_top", "HumanIgG_top"), c("Buffer", "HumanIgG_top"),
              c("GST_top", "array_q05"), c("Buffer", "array_q05"),
              c("GST_top", "array_median"), c("Buffer", "array_median"))
pairs <- Filter(function(p) all(p %in% names(sample_summ)), pairs)
pair_long <- map_dfr(pairs, function(p)
  sample_summ %>% transmute(sample_id, group, x_var = p[1], y_var = p[2],
                            x = .data[[p[1]]], y = .data[[p[2]]],
                            panel = paste(p[2], "vs", p[1])))
p_pairs <- ggplot(pair_long, aes(x, y, colour = group)) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.7) +
  facet_wrap(~panel, scales = "free", ncol = 3) +
  scale_colour_manual(values = group_cols) +
  labs(x = "x variable (log2 MFI)", y = "y variable (log2 MFI)", colour = NULL,
       title = "GST and Buffer against reference controls and array-wide background")
save_fig(p_pairs, pair_long, "link_pairs", w = 11, h = 3.4 * ceiling(length(pairs) / 3))

# 4c. Correlation table (Spearman): pooled, within each group, and pooled after
# centring each variable on its group mean (removes the group split, keeps
# sample-to-sample covariation). Interpret small groups with caution.
sp <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5) return(c(rho = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}
cen <- function(v, g) v - ave(v, g, FUN = function(z) mean(z, na.rm = TRUE))
cor_tab <- map_dfr(combn(metrics, 2, simplify = FALSE), function(p) {
  x <- sample_summ[[p[1]]]; y <- sample_summ[[p[2]]]; g <- sample_summ$group
  res <- list(pooled = sp(x, y), within_centred = sp(cen(x, g), cen(y, g)))
  for (lv in levels(g)) res[[paste0("group_", lv)]] <- sp(x[g == lv], y[g == lv])
  imap_dfr(res, ~ tibble(var1 = p[1], var2 = p[2], subset = .y,
                         rho = .x[["rho"]], p = .x[["p"]], n = .x[["n"]]))
}) %>% mutate(p_adj_BH = p.adjust(p, method = "BH"))
write_csv(cor_tab, file.path(out_dir, "link_correlations.csv"))

# 4d. Heatmap of those correlations: pooled vs within-group.
heat <- cor_tab %>%
  filter(subset %in% c("pooled", "within_centred")) %>%
  mutate(subset = recode(subset, pooled = "Pooled (includes group split)",
                         within_centred = "Within group (group mean removed)"))
heat_sym <- bind_rows(heat, heat %>% rename(var1 = var2, var2 = var1)) %>%
  mutate(var1 = factor(var1, levels = metrics), var2 = factor(var2, levels = metrics))
p_heat <- ggplot(heat_sym, aes(var1, var2, fill = rho)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.8) +
  facet_wrap(~subset) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       limits = c(-1, 1), na.value = "grey90", name = "Spearman") +
  labs(x = NULL, y = NULL, title = "Per-sample correlation between control summaries") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p_heat, heat_sym, "link_correlation_heatmap", w = 11, h = 5.5)

# 4e. Is the Buffer shift present in samples with low GST, and vice versa?
# Splits at the pooled median GST signal and compares Buffer by group.
sample_split <- sample_summ %>%
  mutate(GST_level = if_else(GST_top >= median(GST_top, na.rm = TRUE), "GST high", "GST low"))
split_tab <- sample_split %>%
  group_by(group, GST_level) %>%
  summarise(n = n(), median_Buffer = median(Buffer, na.rm = TRUE),
            median_GST = median(GST_top, na.rm = TRUE), .groups = "drop")
write_csv(split_tab, file.path(out_dir, "link_buffer_by_gst_level_summary.csv"))
p_split <- ggplot(sample_split, aes(group, Buffer, colour = group)) +
  geom_boxplot(outlier.shape = NA, fill = NA, width = 0.5) +
  geom_jitter(width = 0.15, height = 0, size = 1.8, alpha = 0.8) +
  facet_wrap(~GST_level) +
  scale_colour_manual(values = group_cols) +
  labs(x = NULL, y = "Buffer (log2 MFI)", title = "Buffer by group, split at median GST signal") +
  theme(legend.position = "none")
save_fig(p_split, sample_split, "link_buffer_by_gst_level", w = 6.5, h = 4.5)

message("Done. Outputs in ", out_dir)
