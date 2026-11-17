# =============================================================================
# SLIDE-CENTRED DATA  --  repeat the threshold and quotient figures
# =============================================================================
# Re-runs, on slide_centred.csv instead of the filtered raw log2 MFI:
#   ECNP_figures copy/analysis/threshold_curve_mad.R
#     -> threshold_curve_mad.pdf
#   ECNP_figures copy/analysis/proteins_vs_quotients_mad.R
#     -> proteins_vs_q_albumin_mad.pdf, proteins_vs_q_IgG_mad.pdf
#
# slide_centred.csv holds one column per sample (named by subject number, in
# the same order as v0/samples.csv) and one row per spot (same spots and order
# as the raw file). It is reshaped into the raw file's layout (annotation
# columns + S_* sample columns) in a temporary file, which the analysis
# scripts then read through HUPROT_LOG2_LOCAL.
#
# Note: slide_centred = raw log2 MFI minus each sample's median. The robust z
# used by these figures, (x - sample median) / sample MAD, removes that same
# constant, so the figures should match the raw-data versions. This script
# checks that and reports it.
#
# Run from the project root (CDC26-Proj1-Polisetty):
#   Rscript Slide_centered/run_slide_centred.R
# Outputs: Slide_centered/figures/, Slide_centered/tables/
# =============================================================================

PROJECT_ROOT  <- normalizePath(".")
CENTRED_FILE  <- file.path(PROJECT_ROOT, "slide_centred.csv")
RAW_FILE      <- file.path(PROJECT_ROOT, "raw_log2_mfi.csv")
SAMPLES_FILE  <- file.path(PROJECT_ROOT, "v0", "samples.csv")
ECNP_DIR      <- file.path(PROJECT_ROOT, "ECNP_figures copy")
OUT_ROOT      <- file.path(PROJECT_ROOT, "Slide_centered")

stopifnot(file.exists(CENTRED_FILE), file.exists(RAW_FILE), dir.exists(ECNP_DIR))

# --- reshape slide_centred.csv into the raw file's layout -------------------
centred <- read.csv(CENTRED_FILE, check.names = FALSE, colClasses = c(spot_id = "character"))
raw     <- read.csv(RAW_FILE, stringsAsFactors = FALSE, check.names = FALSE)
samples <- read.csv(SAMPLES_FILE, colClasses = c(sample_id = "character"))

stopifnot(identical(centred$spot_id, raw$ID))
stopifnot(all(colnames(centred)[-1] %in% samples$sample_id))
col_names <- samples$array_column[match(colnames(centred)[-1], samples$sample_id)]
stopifnot(all(col_names %in% colnames(raw)))

annot <- raw[, c("Block", "Column", "Rows", "Name", "ID")]
vals  <- centred[, -1]
colnames(vals) <- col_names
layout_file <- file.path(tempdir(), "slide_centred_raw_layout.csv")
utils::write.csv(cbind(annot, vals[, intersect(colnames(raw), col_names)]), layout_file, row.names = FALSE)

# --- how does it differ from the raw data? ----------------------------------
raw_m <- as.matrix(raw[, col_names]); cen_m <- as.matrix(vals)
offset <- raw_m - cen_m
cat(sprintf("slide_centred = raw - one constant per sample: %s (max within-sample SD of the difference %.2g)\n",
            all(apply(offset, 2, stats::sd) < 1e-8), max(apply(offset, 2, stats::sd))))
cat(sprintf("that constant equals the sample median: %s\n",
            isTRUE(all.equal(unname(offset[1, ]), unname(apply(raw_m, 2, stats::median))))))

# --- run the figure scripts on it -------------------------------------------
old_wd <- setwd(ECNP_DIR)
on.exit(setwd(old_wd), add = TRUE)
options(ecnp.out_root = OUT_ROOT)
HUPROT_LOG2_LOCAL <- layout_file
WRITE_CSF_COPY <- FALSE   # the quotient spreadsheet was already written from the raw run

source("analysis/threshold_curve_mad.R")
source("analysis/proteins_vs_quotients_mad.R")

# --- compare with the raw-data tables ---------------------------------------
cmp <- function(name, key) {
  a <- read.csv(file.path(OUT_ROOT, "tables", paste0(name, ".csv")))
  b_file <- file.path(ECNP_DIR, "outputs", "tables", paste0(name, ".csv"))
  if (!file.exists(b_file)) return(invisible(NULL))
  b <- read.csv(b_file)
  num <- intersect(names(a)[vapply(a, is.numeric, logical(1))], names(b))
  cat(sprintf("  %-38s max |slide-centred - raw| = %.3g\n", name,
              max(abs(as.matrix(a[, num]) - as.matrix(b[, num])), na.rm = TRUE)))
}
cat("\nComparison with the raw-data outputs:\n")
cmp("threshold_curve_mad")
cmp("proteins_vs_quotients_mad")
cmp("proteins_vs_quotients_mad_spearman")
cat("\nFigures:", file.path(OUT_ROOT, "figures"), "\n")
