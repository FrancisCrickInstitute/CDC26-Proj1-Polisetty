# =============================================================================
# FIGURE 7  --  Cross-method hit calling and the three-way Venn
# =============================================================================
# Three thresholding methods define case-enriched protein hits: control-based
# outlier detection, fixed z-score thresholding, and rank-based thresholding.
# The top 50 proteins from each method are compared, and the proteins found by
# at least two methods, and by all three, are reported.
#
# Derived from: IRIS_Huprot/scripts/02_outlier_analysis/orthogonal_hit_comparison.r
#               (reduced to the ranking logic in R/hit_calling.R)
#
# Input: the vendor within-array z-score matrix. That IS the "after normalising
# baseline differences" step in the abstract - it removes the global intensity
# shift measured in Figure 5, which would otherwise dominate every ranking.
#
# Tie-breaking is explicit; read the header of R/hit_calling.R before changing
# any parameter.
# =============================================================================

source("R/init.R")

report_header("FIGURE 7 - CROSS-METHOD HIT CALLING (HuProt z-scores)")

d <- load_huprot("zscore")
s <- huprot_samples(d)
cat(sprintf("Spots: %d   Cases: %d   Controls: %d\n",
            nrow(d), length(s$case), length(s$control)))

hits <- call_hits(d)
p <- hits$params

report_section("Parameters")
cat(sprintf("  list length per method  : %d\n", p$top_n))
cat(sprintf("  method 1  outlier       : control median + %g SD, min mean z of case outliers = %g\n",
            p$sd_threshold, p$min_outlier_mean))
cat(sprintf("  method 2  rank          : top %d within each sample\n", p$n_top_rank))
cat(sprintf("  method 3  fixed         : z > %g\n", p$fixed_z))
cat(sprintf("  pseudocount (all odds)  : %g\n", p$pseudocount))
cat("  tie-break               : declared keys, then spot order on the array\n")

r <- hits$regions
report_section("Venn regions")
cat(sprintf("  only %-28s %d\n", METHOD_LABELS["method1"], length(r$only_outlier)))
cat(sprintf("  only %-28s %d\n", METHOD_LABELS["method2"], length(r$only_rank)))
cat(sprintf("  only %-28s %d\n", METHOD_LABELS["method3"], length(r$only_fixed)))
cat(sprintf("  outlier & rank   (only)      %d\n", length(r$outlier_rank)))
cat(sprintf("  outlier & fixed  (only)      %d\n", length(r$outlier_fixed)))
cat(sprintf("  rank    & fixed  (only)      %d\n", length(r$rank_fixed)))
cat(sprintf("  all three methods            %d\n", length(r$all_three)))
cat(sprintf("\n  AT LEAST TWO METHODS         %d\n", length(r$at_least_two)))
cat(sprintf("  ALL THREE METHODS            %d\n", length(r$all_three)))

report_section("High-confidence consensus (all three methods)")
cat("  ", paste(sort(r$all_three), collapse = ", "), "\n", sep = "")

report_section("Identified by exactly two methods")
cat("  outlier & rank : ", paste(sort(r$outlier_rank),  collapse = ", "), "\n", sep = "")
cat("  outlier & fixed: ", paste(sort(r$outlier_fixed), collapse = ", "), "\n", sep = "")
cat("  rank    & fixed: ", paste(sort(r$rank_fixed),    collapse = ", "), "\n", sep = "")

report_section("Rank of each consensus protein within each method")
cons <- sort(r$all_three)
rk <- data.frame(
  Gene = cons,
  Rank_outlier = match(cons, hits$method1$Gene),
  Rank_rank    = match(cons, hits$method2$Gene),
  Rank_fixed   = match(cons, hits$method3$Gene),
  stringsAsFactors = FALSE
)
rk <- rk[order(rk$Rank_outlier + rk$Rank_rank + rk$Rank_fixed), ]
print(rk, row.names = FALSE)
cat("\n  Proteins at rank 50 of any method sit on a tie boundary and are the\n")
cat("  least robust members of the consensus. See Docs/METHODS.md.\n")

# -----------------------------------------------------------------------------
# FIGURE - three-way Venn. Counts and the consensus gene names only.
# -----------------------------------------------------------------------------
r0 <- 1.85
circles <- data.frame(
  x0 = c(-1.05, 1.05, 0), y0 = c(0, 0, 1.25), r = rep(r0, 3),
  set = factor(c("Outlier", "Rank", "Fixed"), levels = c("Outlier", "Rank", "Fixed"))
)
VENN_FILL <- c(Outlier = "#4477AA", Rank = "#44AA99", Fixed = "#DDAA33")

# Counts sit at the visual centroid of each region rather than out at the rim,
# so nothing floats away from its circle.
p_venn <- ggplot() +
  ggforce::geom_circle(data = circles,
                       aes(x0 = x0, y0 = y0, r = r, fill = set),
                       alpha = 0.28, colour = "grey35", linewidth = 0.8) +
  scale_fill_manual(values = VENN_FILL, guide = "none") +
  # exclusive region counts
  annotate("text", x = -1.85, y = -0.72, label = length(r$only_outlier),
           size = 6.5, fontface = "bold", colour = VENN_FILL[["Outlier"]]) +
  annotate("text", x =  1.85, y = -0.72, label = length(r$only_rank),
           size = 6.5, fontface = "bold", colour = VENN_FILL[["Rank"]]) +
  annotate("text", x =  0.00, y =  2.30, label = length(r$only_fixed),
           size = 6.5, fontface = "bold", colour = "#B8860B") +
  # pairwise-only counts
  annotate("text", x =  0.00, y = -1.05, label = length(r$outlier_rank),
           size = 5.5, fontface = "bold") +
  annotate("text", x = -0.92, y =  0.88, label = length(r$outlier_fixed),
           size = 5.5, fontface = "bold") +
  annotate("text", x =  0.92, y =  0.88, label = length(r$rank_fixed),
           size = 5.5, fontface = "bold") +
  # the eight consensus proteins, named in the centre
  annotate("text", x = 0, y = 0.34, label = paste(sort(r$all_three), collapse = "\n"),
           size = 3.5, fontface = "italic", lineheight = 1.05) +
  # set labels, close to their circles
  annotate("text", x = -1.95, y = -2.20, label = "Control-based\noutlier (3 SD)",
           size = 4.2, fontface = "bold", colour = VENN_FILL[["Outlier"]]) +
  annotate("text", x =  1.95, y = -2.20, label = "Rank-based\n(top 100)",
           size = 4.2, fontface = "bold", colour = VENN_FILL[["Rank"]]) +
  annotate("text", x =  0.00, y =  3.36, label = "Fixed threshold (z > 5)",
           size = 4.2, fontface = "bold", colour = "#B8860B") +
  coord_fixed(xlim = c(-3.3, 3.3), ylim = c(-2.75, 3.6)) +
  theme_void()

save_fig(p_venn, "fig07_hit_venn", width = 7.2, height = 7.0)

# -----------------------------------------------------------------------------
# Gene lists  --  tracked in git, these are the inputs to the external SynGO run
# -----------------------------------------------------------------------------
gl <- out_dir("gene_lists")

writeLines(sort(r$all_three),    file.path(gl, "consensus_all_three_methods.txt"))
writeLines(sort(r$at_least_two), file.path(gl, "consensus_at_least_two_methods.txt"))

membership <- data.frame(
  Gene = sort(unique(c(hits$method1$Gene, hits$method2$Gene, hits$method3$Gene))),
  stringsAsFactors = FALSE
)
membership$In_outlier <- membership$Gene %in% hits$method1$Gene
membership$In_rank    <- membership$Gene %in% hits$method2$Gene
membership$In_fixed   <- membership$Gene %in% hits$method3$Gene
membership$N_methods  <- rowSums(membership[, c("In_outlier", "In_rank", "In_fixed")])
membership$Rank_outlier <- match(membership$Gene, hits$method1$Gene)
membership$Rank_rank    <- match(membership$Gene, hits$method2$Gene)
membership$Rank_fixed   <- match(membership$Gene, hits$method3$Gene)
membership <- membership[order(-membership$N_methods, membership$Gene), ]

utils::write.csv(membership, file.path(gl, "top50_method_membership.csv"), row.names = FALSE)
cat("  gene lists  :", file.path("outputs/gene_lists"), "\n")

save_table(hits$method1[, c("Rank", "Gene", "Uniprot", "Case_Outliers_3SD",
                            "Control_Outliers_3SD", "Case_Outlier_Mean_3SD",
                            "LogOdds_3SD")], "fig07_method1_outlier_top50")
save_table(hits$method2[, c("Rank", "Gene", "Uniprot", "Cases_TopN",
                            "Controls_TopN", "Avg_Rank_Cases", "Log_Odds")],
           "fig07_method2_rank_top50")
save_table(hits$method3[, c("Rank", "Gene", "Uniprot", "Case_Hits_Fixed",
                            "Control_Hits_Fixed", "Case_Hit_Mean_Fixed",
                            "LogOdds_Fixed")], "fig07_method3_fixed_top50")

report_section("Done")
cat("SynGO is run externally. Use outputs/gene_lists/consensus_*.txt as its input.\n")
