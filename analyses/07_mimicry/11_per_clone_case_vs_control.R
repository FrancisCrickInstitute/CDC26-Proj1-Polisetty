# =============================================================================
# 07 MIMICRY, step 11  --  Are case hits more pathogen-like than control hits?
# =============================================================================
# Input per_clone_summary.csv scores every array clone against five pathogen
# proteomes (cmv, ebv, hsv1, ecoli, toxo) and five composition-shuffled copies
# of each. Similarity = ungapped windows, loose (>=7 aa, >=70% id) and tight
# (>=9 aa, >=80% id); "_cx" = excluding low-complexity windows.
#
# Per clone and pathogen:
#   real_rate   = n_tight_cx per 100 aa against the real proteome
#   excess      = real_rate - mean rate over the 5 shuffled proteomes
#                 (removes composition / length effects)
#   any_tight   = n_tight_cx > 0 against the real proteome
#
# Per sample (hits = robust z > Z_CUT from 04_hit_rule, one entry per clone):
#   score = mean excess over the sample's hit clones - mean over all array clones
#   frac  = fraction of hit clones with any_tight - same fraction on the array
# Cases vs controls: Wilcoxon, label permutation (difference in means), and a
# linear model adjusting for log(number of hits).
#
# Per clone: Spearman between excess and the case-vs-control hit log odds.
#
# Outputs: results/<VERSION>/07_mimicry_robustz/60_* (tables) and 60_*.pdf
# Run from the project root:
#   Rscript analyses/07_mimicry/11_per_clone_case_vs_control.R
# =============================================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

VERSION <- "v0"
OUT     <- file.path("results", VERSION, "07_mimicry_robustz")
SUMMARY <- "per_clone_summary.csv"
DATA_DIR <- file.path("data", VERSION)   # cleaned CSVs live here, not data/clean/<version>
Z_CUTS  <- c(3, 4, 5)      # 3 = fixed rule from 04_hit_rule; 4, 5 = sensitivity
N_PERM  <- 10000L
SEED    <- 20261113
set.seed(SEED)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Per-clone mimicry ---------------------------------------------------
d <- fread(SUMMARY)
d[, pathogen := sub("_shuf.*$", "", db)][, shuffled := grepl("_shuf", db)]
d[, tight_rate := 100 * n_tight_cx / clone_len]
d[, loose_rate := 100 * n_loose_cx / clone_len]

clone <- merge(
  d[shuffled == FALSE, .(clone, pathogen, clone_len, real_tight = tight_rate,
                         real_loose = loose_rate, any_tight = n_tight_cx > 0)],
  d[shuffled == TRUE, .(shuf_tight = mean(tight_rate), shuf_loose = mean(loose_rate)),
    by = .(clone, pathogen)],
  by = c("clone", "pathogen"))
clone[, excess_tight := real_tight - shuf_tight]
clone[, excess_loose := real_loose - shuf_loose]

# Restrict the background to clones printed on the array
spots <- fread(file.path(DATA_DIR, "spots.csv"))
if (!nrow(spots)) stop("no spots")
array_clones <- unique(spots$clone)
clone <- clone[clone %in% array_clones]

# Genome-wide sanity check: real vs shuffled
realvshuf <- clone[, .(n_clones = .N,
                       mean_real_tight = mean(real_tight), mean_shuf_tight = mean(shuf_tight),
                       frac_excess_pos = mean(excess_tight > 0),
                       wilcox_p = wilcox.test(real_tight, shuf_tight, paired = TRUE)$p.value),
                   by = pathogen]
fwrite(realvshuf, file.path(OUT, "60_real_vs_shuffled.csv"))

# ---- 2. Hits per sample -----------------------------------------------------
samples <- fread(file.path(DATA_DIR, "samples.csv"),
                 colClasses = list(character = "sample_id"))
samples <- samples[group %in% c("case", "control"), .(sample_id, group)]
hits_all <- fread(file.path("results", VERSION, "04_hit_rule", "mad_hit_list.csv"),
                  colClasses = list(character = "sample_id"))
hits_all <- hits_all[clone %in% array_clones]

bg <- clone[, .(bg_excess_tight = mean(excess_tight), bg_excess_loose = mean(excess_loose),
                bg_any = mean(any_tight)), by = pathogen]

perm_p <- function(x, g, n = N_PERM) {
  obs <- mean(x[g == "case"]) - mean(x[g == "control"])
  null <- replicate(n, { s <- sample(g); mean(x[s == "case"]) - mean(x[s == "control"]) })
  c(diff = obs, p = (1 + sum(abs(null) >= abs(obs))) / (n + 1))
}

per_sample_all <- list(); tests <- list()
for (zc in Z_CUTS) {
  h <- unique(hits_all[robust_z > zc, .(sample_id, clone)])
  nh <- h[, .(n_hits = .N), by = sample_id]
  ps <- merge(h, clone, by = "clone", allow.cartesian = TRUE)[
    , .(n_hits = .N, excess_tight = mean(excess_tight), excess_loose = mean(excess_loose),
        frac_any = mean(any_tight)), by = .(sample_id, pathogen)]
  ps <- merge(ps, bg, by = "pathogen")
  ps[, `:=`(score_tight = excess_tight - bg_excess_tight,
            score_loose = excess_loose - bg_excess_loose,
            frac_any_vs_bg = frac_any - bg_any)]
  ps <- merge(ps, samples, by = "sample_id")
  ps[, z_cut := zc]
  per_sample_all[[as.character(zc)]] <- ps

  for (pg in unique(ps$pathogen)) for (m in c("score_tight", "score_loose", "frac_any_vs_bg")) {
    x <- ps[pathogen == pg]
    pp <- perm_p(x[[m]], x$group)
    fit <- lm(as.formula(paste(m, "~ group + log(n_hits)")), data = x)
    co <- coef(summary(fit))["groupcontrol", ]
    tests[[length(tests) + 1]] <- data.table(
      z_cut = zc, pathogen = pg, metric = m,
      n_case = sum(x$group == "case"), n_control = sum(x$group == "control"),
      median_case = median(x[group == "case"][[m]]),
      median_control = median(x[group == "control"][[m]]),
      mean_diff_case_minus_control = pp[["diff"]], perm_p = pp[["p"]],
      wilcox_p = wilcox.test(x[[m]] ~ x$group, exact = FALSE)$p.value,
      # one-sample: are case / control hits above array background at all?
      case_vs_bg_p = wilcox.test(x[group == "case"][[m]], mu = 0, exact = FALSE)$p.value,
      control_vs_bg_p = wilcox.test(x[group == "control"][[m]], mu = 0, exact = FALSE)$p.value,
      lm_case_minus_control_adj_nhits = -co[["Estimate"]], lm_p = co[["Pr(>|t|)"]])
  }
}
per_sample <- rbindlist(per_sample_all)
tests <- rbindlist(tests)
tests[, perm_padj := p.adjust(perm_p, "BH"), by = .(z_cut, metric)]
fwrite(per_sample, file.path(OUT, "60_per_sample_mimicry.csv"))
fwrite(tests, file.path(OUT, "60_case_vs_control_tests.csv"))

# ---- 3. Per clone: case-vs-control hit enrichment vs mimicry ----------------
hs <- fread(file.path("results", VERSION, "04_hit_rule", "mad_hits_per_spot.csv"))
hs <- hs[clone %in% array_clones & (n_hit_case + n_hit_control) >= 3]
n_case <- sum(samples$group == "case"); n_ctrl <- sum(samples$group == "control")
hs[, log_or := log(((n_hit_case + 0.5) / (n_case - n_hit_case + 0.5)) /
                   ((n_hit_control + 0.5) / (n_ctrl - n_hit_control + 0.5)))]
hs <- hs[, .(log_or = mean(log_or)), by = clone]
pc <- merge(hs, clone, by = "clone")
per_clone_tests <- pc[, .(n_clones = .N,
                          rho_excess_tight = cor(log_or, excess_tight, method = "spearman"),
                          p_excess_tight = cor.test(log_or, excess_tight, method = "spearman", exact = FALSE)$p.value,
                          rho_excess_loose = cor(log_or, excess_loose, method = "spearman"),
                          p_excess_loose = cor.test(log_or, excess_loose, method = "spearman", exact = FALSE)$p.value),
                      by = pathogen]
fwrite(per_clone_tests, file.path(OUT, "60_per_clone_logor_vs_mimicry.csv"))

# ---- 4. Figure --------------------------------------------------------------
fig_dat <- per_sample[z_cut == 3]
fwrite(fig_dat, file.path(OUT, "60_per_sample_mimicry_z3_figure_data.csv"))
p <- ggplot(fig_dat, aes(group, score_tight, colour = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.7) +
  facet_wrap(~ pathogen, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = c(case = "#D55E00", control = "#0072B2"), guide = "none") +
  labs(x = NULL, y = "Pathogen similarity of hit clones\n(excess over shuffled, minus array mean)",
       title = "Per-sample pathogen similarity of hits (robust z > 3)") +
  theme_bw()
ggsave(file.path(OUT, "60_per_sample_mimicry_z3.pdf"), p, width = 11, height = 3.8)

writeLines(capture.output(sessionInfo()), file.path(OUT, "60_sessionInfo.txt"))
cat("Done. Seed:", SEED, "\n")
