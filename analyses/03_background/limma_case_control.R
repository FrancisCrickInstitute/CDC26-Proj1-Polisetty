# Do cases differ from controls on average?
#
# Run from the repo root, after analyses/02_qc/qc.py:
#   Rscript analyses/03_background/limma_case_control.R
# Reads data/clean/qc/. Writes three figures to results/qc/03_background/plots/ and
# six tables to results/qc/03_background/tables/.
#
# Two tests:
#   1. One number per person, the mean of their protein spots, cases against controls.
#   2. limma at every protein spot.
# Three versions of the readings:
#   Original readings   log2_mfi.csv
#   Centred             slide_centred.csv, the slide's median subtracted
#   Z score             slide_zscore.csv, then divided by the slide's spread
# Four limma models:
#   Group only | + storage time | + storage time, age, sex | + storage time, CSF IgG
# Every test runs on all people, and again without anyone whose CSF IgG is unusually high.
# The buffer spots carry no protein, so a group difference there cannot be binding to a protein.
# Shuffled group labels show what chance gives.

suppressPackageStartupMessages({
  library(limma)
  library(data.table)
  library(ggplot2)
})

data_dir <- "data/clean/qc"
out_dir <- "results/qc/03_background"
fdr_cut <- 0.05
n_shuffles <- 200            # limma fits per version
n_average_shuffles <- 10000  # for the one-number-per-person test
high_limit <- 3              # CSF IgG is unusually high when log2 CSF IgG is this many robust SDs above the median
hidden <- 0.001              # the MA and volcano plots leave out this share of spots at each end of an axis
set.seed(20261111)

read <- function(name, ...) fread(file.path(data_dir, name), header = TRUE, ...)
samples <- read("samples.csv", colClasses = list(character = "sample_id"))
ids <- samples$sample_id
spots <- read("spots.csv")
tables <- list("Original readings" = read("log2_mfi.csv"), "Centred" = read("slide_centred.csv"),
               "Z score" = read("slide_zscore.csv"))
for (table in tables) stopifnot(identical(table$spot_id, spots$spot_id))
controls <- read("controls_log2_mfi.csv")

flags <- grep("^flag_", names(spots), value = TRUE)
if (!length(flags)) stop("spots.csv has no flag columns. Run qc.py first.")
usable <- !Reduce(`|`, lapply(flags, function(f) as.logical(spots[[f]])))
as_matrix <- function(table) as.matrix(table[, ids, with = FALSE])

slide_median <- samples$slide_median_log2
slide_spread <- samples$slide_spread_log2
buffer <- as_matrix(controls[name == "Buffer"])
if (!nrow(buffer)) stop("No Buffer control spots found")
versions <- lapply(tables, function(table) list(protein = as_matrix(table)[usable, ]))
versions[["Original readings"]]$buffer <- buffer
versions[["Centred"]]$buffer <- sweep(buffer, 2, slide_median)
versions[["Z score"]]$buffer <- sweep(sweep(buffer, 2, slide_median), 2, slide_spread, "/")
units <- c("Original readings" = "log2 MFI", "Centred" = "log2, slide median subtracted", "Z score" = "robust z")
shown_as <- c("Original readings" = "Original readings (log2 MFI)", "Centred" = "Centred (log2)", "Z score" = "Z score")
print_amount <- spots$print_amount_log2[usable]

storage <- grep("^days in freezer", tolower(names(samples)))
if (length(storage) != 1) stop("samples.csv needs one storage-time column")
people <- data.frame(
  group = factor(samples$group, levels = c("control", "case")),
  storage_years = samples[[storage]] / 365.25,
  age = samples$age,
  sex = factor(samples$gender),
  log2_csf_igg = log2(samples$CSF_IgG))
if (anyNA(people)) stop("A covariate is missing for at least one person")
gap <- people$log2_csf_igg - median(people$log2_csf_igg)
people$high_csf_igg <- gap / (1.4826 * median(abs(gap))) > high_limit
subsets <- list("All people" = rep(TRUE, nrow(people)))
if (any(people$high_csf_igg)) subsets[["Without unusually high CSF IgG"]] <- !people$high_csf_igg
cat(sum(people$high_csf_igg), "of", nrow(people), "people have unusually high CSF IgG\n")

models <- list(
  "Group only" = ~ group,
  "+ storage time" = ~ group + storage_years,
  "+ storage time, age, sex" = ~ group + storage_years + age + sex,
  "+ storage time, CSF IgG" = ~ group + storage_years + log2_csf_igg)

for (kind in c("plots", "tables")) dir.create(file.path(out_dir, kind), recursive = TRUE, showWarnings = FALSE)
colours <- c("Higher in cases" = "#2a78d6", "Higher in controls" = "#eb6834", "No difference found" = "#b9b8b3")
group_colours <- c(case = "#2a78d6", control = "#eb6834")
style <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(hjust = 0, face = "bold", size = 8),
        legend.position = "bottom", plot.title.position = "plot", plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "#52514e", size = 9), plot.background = element_rect(fill = "white", colour = NA))
n_spots <- format(sum(usable), big.mark = ",")

# A shuffle p-value counts the real result as one of the shuffles, so it is never 0 (Phipson and Smyth 2010).
p_from_shuffles <- function(exceeds) (sum(exceeds) + 1) / (length(exceeds) + 1)

# ---- 1. one number per person ----
average_test <- function(values, who) {
  who$value <- values
  cases <- who$value[who$group == "case"]
  ctrls <- who$value[who$group == "control"]
  seen <- mean(cases) - mean(ctrls)
  welch <- t.test(cases, ctrls)
  null <- replicate(n_average_shuffles, {
    g <- sample(who$group)
    mean(who$value[g == "case"]) - mean(who$value[g == "control"])
  })
  adjusted <- lm(value ~ group + storage_years + log2_csf_igg, who)
  data.table(n_cases = length(cases), n_controls = length(ctrls), mean_cases = mean(cases), mean_controls = mean(ctrls),
             difference = seen, ci_low = welch$conf.int[1], ci_high = welch$conf.int[2],
             shuffle_p = p_from_shuffles(abs(null) >= abs(seen)),
             adjusted_difference = coef(adjusted)[["groupcase"]],
             adjusted_ci_low = confint(adjusted)["groupcase", 1], adjusted_ci_high = confint(adjusted)["groupcase", 2],
             adjusted_p = summary(adjusted)$coefficients["groupcase", "Pr(>|t|)"])
}
averages <- rbindlist(lapply(names(versions), function(v) data.table(
  version = v, sample_id = ids, group = as.character(people$group), high_csf_igg = people$high_csf_igg,
  average = colMeans(versions[[v]]$protein))))
average_tests <- rbindlist(lapply(names(versions), function(v) rbindlist(lapply(names(subsets), function(s) {
  keep <- subsets[[s]]
  cbind(data.table(version = v, people = s, unit = units[[v]]), average_test(colMeans(versions[[v]]$protein)[keep], people[keep, ]))
}))))
fwrite(average_tests, file.path(out_dir, "tables", "average_per_person.csv"))
fwrite(averages, file.path(out_dir, "tables", "average_per_person_points.csv"))

averages[, version := factor(version, names(versions))]
labels <- average_tests[people == "All people", .(version = factor(version, names(versions)), label = sprintf(
  "cases minus controls %+.3f\n95%% CI %+.3f to %+.3f\nshuffled labels p = %s", difference, ci_low, ci_high,
  format(signif(shuffle_p, 2), scientific = FALSE)))]
group_sizes <- table(averages[version == names(versions)[1], group])
per_person <- ggplot(averages, aes(group, average)) +
  geom_jitter(data = averages[high_csf_igg == FALSE], aes(colour = group), width = 0.15, height = 0, size = 1.6, alpha = 0.85) +
  geom_point(data = averages[high_csf_igg == TRUE], aes(fill = group), shape = 21, colour = "black", size = 2.6, stroke = 0.8) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3) +
  geom_text(data = labels, aes(x = 1.5, y = Inf, label = label), vjust = 1.15, size = 2.9, lineheight = 0.95) +
  facet_wrap(~ version, scales = "free_y", labeller = as_labeller(shown_as)) +
  scale_x_discrete(labels = function(g) sprintf("%s (n = %d)", g, as.integer(group_sizes[g]))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  scale_colour_manual(values = group_colours, guide = "none") + scale_fill_manual(values = group_colours, guide = "none") +
  labs(title = "Do cases read higher than controls on average?",
       subtitle = paste0("Point: one person, the mean of their ", n_spots, " protein spots. Bar: group mean. CI: Welch. ",
                         "Ring: CSF IgG more than ", high_limit, " robust SDs above the median. Exploratory."),
       x = NULL, y = "Mean of the person's protein spots") + style
ggsave(file.path(out_dir, "plots", "average_per_person.png"), per_person, width = 11, height = 4.6, dpi = 200)

# ---- 2. one comparison per spot ----
compare <- function(readings, design) {
  fit <- eBayes(lmFit(readings, design), trend = TRUE, robust = TRUE)
  topTable(fit, coef = "groupcase", number = Inf, sort.by = "none")
}
headline <- function(result) c(
  median_difference = median(result$logFC),
  percent_higher_in_cases = 100 * mean(result$logFC > 0),
  n_higher_in_cases = sum(result$adj.P.Val < fdr_cut & result$logFC > 0),
  n_higher_in_controls = sum(result$adj.P.Val < fdr_cut & result$logFC < 0))

results <- list()
buffers <- list()
summary_rows <- list()
for (s in names(subsets)) for (v in names(versions)) for (m in names(models)) {
  keep <- subsets[[s]]
  design <- model.matrix(models[[m]], people[keep, ])
  result <- compare(versions[[v]]$protein[, keep], design)
  buffer_difference <- lmFit(versions[[v]]$buffer[, keep], design)$coefficients[, "groupcase"]
  key <- paste(s, v, m)
  results[[key]] <- data.table(people = s, version = v, model = m, spot_id = spots$spot_id[usable], gene = spots$gene[usable],
                               average = result$AveExpr, difference = result$logFC, p = result$P.Value, fdr = result$adj.P.Val)
  buffers[[key]] <- data.table(people = s, version = v, model = m, average = rowMeans(versions[[v]]$buffer[, keep]), difference = buffer_difference)
  summary_rows[[key]] <- data.table(
    people = s, version = v, model = m, n_people = sum(keep), n_spots = nrow(result), t(headline(result)),
    smallest_fdr = min(result$adj.P.Val),
    buffer_spots_median_difference = median(buffer_difference),
    rho_difference_vs_print_amount = cor(result$logFC, print_amount, method = "spearman"))
}
summary_table <- rbindlist(summary_rows)

# What chance gives: the group-only comparison on all people, with the group labels shuffled.
first <- quote(people == "All people" & model == "Group only")
for (v in names(versions)) {
  null <- t(replicate(n_shuffles, {
    shuffled <- transform(people, group = sample(group))
    headline(compare(versions[[v]]$protein, model.matrix(~ group, shuffled)))
  }))
  seen <- unlist(summary_table[eval(first) & version == v, .(median_difference, percent_higher_in_cases, n_higher_in_cases, n_higher_in_controls)])
  n_null <- null[, "n_higher_in_cases"] + null[, "n_higher_in_controls"]
  summary_table[eval(first) & version == v, `:=`(
    shuffle_p_median_difference = p_from_shuffles(abs(null[, "median_difference"]) >= abs(seen["median_difference"])),
    shuffle_p_percent_higher = p_from_shuffles(abs(null[, "percent_higher_in_cases"] - 50) >= abs(seen["percent_higher_in_cases"] - 50)),
    shuffle_p_n_significant = p_from_shuffles(n_null >= seen["n_higher_in_cases"] + seen["n_higher_in_controls"]),
    shuffled_n_significant_95th = quantile(n_null, 0.95))]
}
fwrite(summary_table, file.path(out_dir, "tables", "limma_summary.csv"))
all_results <- rbindlist(results)
fwrite(all_results[, .(people, version, model, spot_id, gene, average = signif(average, 5), difference = signif(difference, 4),
                       p = signif(p, 3), fdr = signif(fdr, 3))],
       file.path(out_dir, "tables", "limma_results.csv"))
# The ten strongest spots of every comparison, so they can be read even when none passes the cutoff.
top_spots <- all_results[order(p), head(.SD, 10), by = .(people, version, model)]
fwrite(top_spots[, .(people, version, model, spot_id, gene, difference = signif(difference, 4), p = signif(p, 3), fdr = signif(fdr, 3))],
       file.path(out_dir, "tables", "limma_top_spots.csv"))

# ---- MA and volcano figures: all people, two versions, two models. The tables hold the rest. ----
shown_versions <- c("Original readings", "Centred")
shown_models <- c("Group only", "+ storage time, CSF IgG")
shown <- quote(people == "All people" & version %in% shown_versions & model %in% shown_models)
shown_results <- all_results[eval(shown)]
shown_buffers <- rbindlist(buffers)[eval(shown)]
shown_summary <- summary_table[eval(shown)]
panel_levels <- as.vector(t(outer(shown_as[shown_versions], shown_models, paste, sep = "  |  ")))
label_panels <- function(table) table[, panel := factor(paste(shown_as[version], model, sep = "  |  "), levels = panel_levels)]
shown_results[, call := fifelse(fdr < fdr_cut & difference > 0, "Higher in cases",
                                fifelse(fdr < fdr_cut & difference < 0, "Higher in controls", "No difference found"))]
shown_results[, call := factor(call, levels = c("No difference found", "Higher in controls", "Higher in cases"))]
label_panels(shown_results); label_panels(shown_buffers); label_panels(shown_summary)
fwrite(shown_buffers, file.path(out_dir, "tables", "limma_ma_buffer_spots.csv"))

# Every panel of one version shares its axes. The most extreme spots are left out so the rest can be seen.
limits <- shown_results[, .(x_low = quantile(average, hidden), x_high = quantile(average, 1 - hidden),
                            y_high = quantile(abs(difference), 1 - hidden), p_high = quantile(-log10(p), 1 - hidden)), by = version]
shown_results <- merge(shown_results, limits, by = "version")
setorder(shown_results, call)  # draw the grey points first
frame <- merge(unique(shown_results[, .(version, model, panel)]), limits, by = "version")
points <- guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
reading_note <- paste0("Rows: version of the readings. Columns: covariates. The most extreme ", 100 * hidden,
                       "% of spots at each end of an axis are not drawn.\nThe z score version and the other models are in limma_summary.csv. Exploratory.")
counts <- paste0(n_spots, " spots, ", nrow(people), " people")

inside <- shown_results[average >= x_low & average <= x_high & abs(difference) <= y_high]
inside[, bin := cut(frank(average) / .N, 25), by = panel]
trend <- inside[, .(average = median(average), difference = median(difference)), by = .(panel, bin)]
shown_summary[, ma_label := sprintf("median %+.2f\n%.0f%% of spots above 0\nbuffer spots %+.2f",
                                    median_difference, percent_higher_in_cases, buffer_spots_median_difference)]
ma <- ggplot(inside, aes(average, difference)) +
  geom_blank(data = frame, aes(x = x_low, y = -y_high)) + geom_blank(data = frame, aes(x = x_high, y = y_high)) +
  geom_point(aes(colour = call), size = 0.15, alpha = 0.35) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_line(data = trend, colour = "black", linewidth = 0.5) +
  geom_point(data = shown_buffers, shape = 23, fill = "white", colour = "black", size = 1, stroke = 0.3) +
  geom_text(data = shown_summary, aes(x = Inf, y = -Inf, label = ma_label), hjust = 1.05, vjust = -0.3, size = 2.6, lineheight = 0.95) +
  facet_wrap(~ panel, ncol = length(shown_models), scales = "free") +
  scale_colour_manual(values = colours, name = sprintf("limma, FDR %g%%", 100 * fdr_cut)) + points +
  labs(title = "MA plot. Does the case and control difference depend on how bright the spot is?",
       subtitle = paste0("Point: one protein spot (", counts, "). Line: median difference in 25 bins of signal. ",
                         "Diamonds: buffer spots.\n", reading_note),
       x = "Mean signal of the spot across people", y = "Cases minus controls") + style
ggsave(file.path(out_dir, "plots", "limma_ma.png"), ma, width = 10, height = 8, dpi = 200)

inside <- shown_results[abs(difference) <= y_high & -log10(p) <= p_high]
shown_summary[, volcano_label := sprintf("higher in cases %s\nhigher in controls %s",
                                         format(n_higher_in_cases, big.mark = ",", trim = TRUE),
                                         format(n_higher_in_controls, big.mark = ",", trim = TRUE))]
volcano <- ggplot(inside, aes(difference, -log10(p))) +
  geom_blank(data = frame, aes(x = -y_high, y = 0)) + geom_blank(data = frame, aes(x = y_high, y = p_high)) +
  geom_point(aes(colour = call), size = 0.15, alpha = 0.35) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_text(data = shown_summary, aes(x = -Inf, y = Inf, label = volcano_label), hjust = -0.05, vjust = 1.2, size = 2.6, lineheight = 0.95) +
  facet_wrap(~ panel, ncol = length(shown_models), scales = "free") +
  scale_colour_manual(values = colours, name = sprintf("limma, FDR %g%%", 100 * fdr_cut)) + points +
  labs(title = "Volcano plot. At how many spots do cases differ from controls?",
       subtitle = paste0("Point: one protein spot (", counts, "). Counts: spots that pass FDR ", 100 * fdr_cut, "%.\n", reading_note),
       x = "Cases minus controls", y = "-log10 p") + style
ggsave(file.path(out_dir, "plots", "limma_volcano.png"), volcano, width = 10, height = 8, dpi = 200)

options(width = 220)
cat("\nOne number per person\n")
print(average_tests[, .(version, people, n_cases, n_controls, difference = signif(difference, 3), ci_low = signif(ci_low, 3),
                        ci_high = signif(ci_high, 3), shuffle_p, adjusted_difference = signif(adjusted_difference, 3),
                        adjusted_p = signif(adjusted_p, 3))])
cat("\nOne comparison per spot\n")
print(summary_table[, .(people, version, model, median_difference = round(median_difference, 3),
                        percent_higher = round(percent_higher_in_cases, 1), n_higher_in_cases, n_higher_in_controls,
                        smallest_fdr = signif(smallest_fdr, 2), buffer = round(buffer_spots_median_difference, 3),
                        rho_print = round(rho_difference_vs_print_amount, 2))])
cat("\nWrote three figures and six tables to", out_dir, "\n")
