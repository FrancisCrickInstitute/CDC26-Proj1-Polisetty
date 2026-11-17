# =============================================================================
# RANGE OF THE SCORES  vs  ALBUMIN AND IgG QUOTIENTS
# =============================================================================
# For each sample, the range (highest minus lowest value over all spots) of
#   z-score         (x - sample mean)   / sample SD
#   robust z score  (x - sample median) / sample MAD   (MAD scaled by 1.4826)
# computed from the filtered raw log2 MFI (slide_centred.csv gives the same
# scores), plotted against
#   q_albumin = CSF albumin / serum albumin
#   q_IgG     = CSF IgG     / serum IgG
# (CSF mg/L converted to g/L; shown in units of 1e-3). Baseline samples only.
#
# Four plots, saved individually and together:
#   range_zscore_vs_q_albumin, range_robust_z_vs_q_albumin,
#   range_zscore_vs_q_IgG,     range_robust_z_vs_q_IgG,  range_vs_quotients_all
# Each: one point per subject, coloured by group, log x axis, linear fit per
# group (95% band), Spearman rho for all / cases / controls.
#
# Run from the project root (CDC26-Proj1-Polisetty):
#   Rscript Range_vs_quotients/range_vs_quotients.R
# Outputs: Range_vs_quotients/figures/, Range_vs_quotients/tables/
# =============================================================================

PROJECT_ROOT <- normalizePath(".")
OUT_ROOT     <- file.path(PROJECT_ROOT, "Range_vs_quotients")
CSF_FILE     <- file.path(PROJECT_ROOT, "igg_albumin.xlsx")
N_LABEL      <- 3   # label the subjects with the highest quotient
SEED         <- 20261112

old_wd <- setwd(file.path(PROJECT_ROOT, "ECNP_figures copy"))
on.exit(setwd(old_wd), add = TRUE)
options(ecnp.out_root = OUT_ROOT)
source("R/init.R")
source("R/hit_calling_mad.R")
set.seed(SEED)

report_header("RANGE OF z AND ROBUST z vs ALBUMIN AND IgG QUOTIENTS")

# --- per-sample range of each score ------------------------------------------
raw <- utils::read.csv(HUPROT_LOG2_LOCAL, stringsAsFactors = FALSE)
samp <- grep(SAMPLE_PATTERN, colnames(raw), value = TRUE)
X <- as.matrix(raw[, samp])
score_range <- function(Z) apply(Z, 2, function(v) diff(range(v, na.rm = TRUE)))
rng <- data.frame(
  sample = samp, subject = subject_key(samp),
  Group = ecnp_group(ifelse(grepl(CASE_PATTERN, samp), "Case", "Control")),
  range_zscore   = score_range(scale_per_sample(X, "zscore")),
  range_robust_z = score_range(scale_per_sample(X, "mad")),
  stringsAsFactors = FALSE)

# --- quotients (baseline) -------------------------------------------------------
csf <- as.data.frame(readxl::read_excel(CSF_FILE))
csf <- csf[csf$Type == "Baseline", ]
csf$q_albumin <- (csf$CSF_Albumin / 1000) / csf$Serum_Albumin
csf$q_IgG     <- (csf$CSF_IgG     / 1000) / csf$Serum_IgG
csf$subject   <- subject_key(csf$Sample)

dat <- merge(rng, csf[, c("subject", "q_albumin", "q_IgG")], by = "subject")
cat(sprintf("Samples matched to a baseline CSF row: %d of %d\n", nrow(dat), length(samp)))
dat$label <- sub("^S_", "", dat$sample)
save_table(dat, "range_vs_quotients")

# --- Spearman and plots, for the full set and without the outlier ------------
SCORES    <- c(range_zscore = "z-score (mean / SD)", range_robust_z = "robust z score (median / MAD)")
QUOTIENTS <- c(q_albumin = "Albumin quotient", q_IgG = "IgG quotient")
# one colour per score, not per group: the fit is a single line over all samples
SCORE_COLOURS <- c(range_zscore = "#332288", range_robust_z = "#44AA99")
# the subject with the highest IgG quotient; the variant without it shows how
# much of each trend rests on that one subject. Picked from the data, so no ID is written here.
OUTLIER <- dat$sample[which.max(dat$q_IgG)]
VARIANTS <- list(list(suffix = "",         drop = character(0), note = sprintf("all %d subjects", nrow(dat))),
                 list(suffix = "_no_outlier",  drop = OUTLIER,      note = sprintf("without %s", sub("^S_", "", OUTLIER))))

fmt_rho_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.2g", p))

spearman_table <- function(df) do.call(rbind, lapply(names(SCORES), function(y)
  do.call(rbind, lapply(names(QUOTIENTS), function(q) do.call(rbind, lapply(c("All", "Case", "Control"), function(g) {
    xx <- if (g == "All") df else df[df$Group == g, ]
    ct <- suppressWarnings(stats::cor.test(xx[[q]], xx[[y]], method = "spearman", exact = FALSE))
    data.frame(score = y, quotient = q, group = g, n = nrow(xx),
               rho = unname(ct$estimate), p = ct$p.value)
  }))))))

# One fitted line over all samples; group is shown by the point shape only.
plot_range <- function(df, cors, y, q) {
  cc <- cors[cors$score == y & cors$quotient == q & cors$group == "All", ]
  lab_pts <- df[order(-df[[q]]), ][seq_len(min(N_LABEL, nrow(df))), ]
  col <- SCORE_COLOURS[[y]]
  ggplot(df, aes(.data[[q]] * 1000, .data[[y]])) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = col, fill = col,
                alpha = 0.15, linewidth = 0.9) +
    geom_point(aes(shape = Group), size = 2.4, alpha = 0.85, colour = col) +
    ggrepel::geom_text_repel(data = lab_pts, aes(label = label), size = 3.2, colour = "grey30",
                             min.segment.length = 0, segment.size = 0.25, seed = SEED,
                             show.legend = FALSE) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("n = %d, rho = %.2f, %s", cc$n, cc$rho, fmt_rho_p(cc$p)),
             hjust = 1.03, vjust = 1.3, size = 3.4, colour = "grey25") +
    scale_x_log10(breaks = c(1, 2, 3, 5, 7, 10, 15, 20, 30)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.22))) +
    scale_shape_group() +
    guides(shape = guide_legend(override.aes = list(colour = "grey25", size = 2.6))) +
    labs(x = sprintf("%s  (CSF / serum, x 10^-3, log scale)", QUOTIENTS[[q]]),
         y = sprintf("Range of the %s\n(highest - lowest spot, per sample)", SCORES[[y]]),
         title = sprintf("Range of the %s vs %s", sub(" \\(.*", "", SCORES[[y]]),
                         sub("^Albumin", "albumin", QUOTIENTS[[q]]))) +
    theme_ecnp(base_size = 13) +
    theme(legend.position = "top", legend.justification = "left", legend.title = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          plot.title = element_text(face = "bold", hjust = 0, size = 13.5),
          plot.title.position = "plot")
}

for (v in VARIANTS) {
  df <- dat[!dat$sample %in% v$drop, ]
  cors <- spearman_table(df)
  save_table(cors, paste0("range_vs_quotients_spearman", v$suffix))
  report_section(sprintf("Spearman correlation of the per-sample range with each quotient (%s)", v$note))
  print(transform(cors, rho = round(rho, 2), p = signif(p, 2)), row.names = FALSE)
  report_section(sprintf("Range per group (%s)", v$note))
  for (y in names(SCORES))
    report_group_test(SCORES[[y]], df[[y]][df$Group == "Case"], df[[y]][df$Group == "Control"])

  plots <- list(
    range_zscore_vs_q_albumin   = plot_range(df, cors, "range_zscore",   "q_albumin"),
    range_robust_z_vs_q_albumin = plot_range(df, cors, "range_robust_z", "q_albumin"),
    range_zscore_vs_q_IgG       = plot_range(df, cors, "range_zscore",   "q_IgG"),
    range_robust_z_vs_q_IgG     = plot_range(df, cors, "range_robust_z", "q_IgG"))
  for (nm in names(plots)) save_fig(plots[[nm]], paste0(nm, v$suffix), width = 7, height = 5.6)

  all4 <- patchwork::wrap_plots(plots, ncol = 2, guides = "collect") +
    patchwork::plot_annotation(
      title = sprintf("Per-sample range of the z-score and the robust z score vs the albumin and IgG quotients (%s)", v$note),
      subtitle = paste0("Each point is one subject (baseline); shape shows the group. One linear fit over all subjects, 95% band; ",
                        "colour marks which score is plotted.\nrho: Spearman over all subjects. ",
                        sprintf("Labels: the %d subjects with the highest quotient.", N_LABEL)),
      tag_levels = "A",
      theme = theme(plot.title = element_text(face = "bold", size = 15),
                    plot.subtitle = element_text(size = 11, colour = "grey30"))) &
    theme(legend.position = "top")
  save_fig(all4, paste0("range_vs_quotients_all", v$suffix), width = 14, height = 11.5)
}

report_section("Done")
