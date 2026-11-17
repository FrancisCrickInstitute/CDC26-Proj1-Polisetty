# =============================================================================
# STRESS TEST 4  --  Per-spot p-values across a defensible regime
# =============================================================================
# 01 gives per-spot p-values at ONE setting. That is invalid for spots that only
# surface elsewhere in parameter space: a spot never selected at the default is
# also never selected under the null there, so it gets a tiny and meaningless p.
#
# The fix is to make the null match the statistic. The statistic is "in how many
# settings of a defensible regime does this spot reach three-way consensus", so
# each permutation re-runs the WHOLE regime.
#
# This is the analysis that surfaces candidates the default setting misses.
# The knob responsible is the rank depth (n_top).
#
# IMPORTANT: these are MARGINAL p-values. They are valid for a spot chosen in
# advance, but the spots here were chosen by looking at 23,044 of them, and no
# multiplicity correction is applied. For the family-wise version -- a much
# bigger grid, a graded score, and a rank-matched null -- see
# 15_comprehensive_regime_score.R, which supersedes this for interpretation.
# This script is kept because it is what the figure panel in 14 is built from.
#
# Runtime ~5 min.
# =============================================================================

source("stress/R/hitcalling_core.R")
hdr("STRESS TEST 4 - REGIME-WIDE PERMUTATION")

REGIME <- expand.grid(sd_thr = c(3, 3.5), min_om = c(2.5, 3.5),
                      n_top = c(100, 200), fixed_z = c(4.5, 5.5),
                      top_n = 50, pc = 0.5)
NPERM <- 300
set.seed(31)
cat(sprintf("regime: %d settings | permutations: %d\n", nrow(REGIME), NPERM))

# how many settings of the regime select each spot
regime_rate <- function(is_case) {
  k <- mk_cache(is_case); v <- integer(nrow(Z))
  for (i in seq_len(nrow(REGIME))) {
    s <- three_way(k, REGIME$sd_thr[i], REGIME$min_om[i], REGIME$n_top[i],
                   REGIME$fixed_z[i], REGIME$top_n[i], REGIME$pc[i])
    v[s] <- v[s] + 1L
  }
  v
}
obs <- regime_rate(IS_CASE)
ge <- integer(nrow(Z)); t0 <- Sys.time()
for (p in seq_len(NPERM)) {
  ge <- ge + as.integer(regime_rate(shuffle_labels()) >= obs & obs > 0)
  if (p %% 100 == 0) cat(sprintf("  %d/%d (%.0f s)\n", p, NPERM,
                                 as.numeric(difftime(Sys.time(), t0, units="secs"))))
}
pv <- (ge + 1)/(NPERM + 1)

sel <- which(obs > 0)
res <- data.frame(ID = ID[sel], Gene = GENE[sel], settings = obs[sel],
                  pct = round(100*obs[sel]/nrow(REGIME)), perm_p = round(pv[sel], 4),
                  stringsAsFactors = FALSE)
res <- res[order(-res$settings, res$perm_p), ]
res$BH <- round(p.adjust(res$perm_p, "BH"), 4)

sec(sprintf("Spots reaching three-way consensus anywhere in the regime: %d", nrow(res)))
print(res, row.names = FALSE)
cat("\n-> only a small, coherent neighbourhood of spots is reachable. Candidates\n")
cat("   outside the default setting are switched on\n")
cat("   almost entirely by the rank depth n_top, which is as arbitrary a choice\n")
cat("   as any other.\n")
cat("\n-> these p-values are MARGINAL. See 15_comprehensive_regime_score.R for the\n")
cat("   family-wise test, which does not support any of them.\n")

saveRDS(list(REGIME = REGIME, obs = obs, pv = pv, res = res),
        file.path(out_stress(), "04_regime_permutation.rds"))
utils::write.csv(res, file.path(out_stress(), "04_regime_candidates.csv"), row.names = FALSE)
cat("\nsaved to outputs/stress/\n")
