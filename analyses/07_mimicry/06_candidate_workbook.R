# =============================================================================
# 07 MIMICRY  --  the candidate gene viral-similarity workbook
# =============================================================================
# One worked example, written as an .xlsx: how much does the candidate gene resemble the
# proteins of each human-infecting virus, and who was hit on the array.
#
# Similarity metric (from step 4): the best UNGAPPED local alignment
# (Smith-Waterman, PAM30, gaps forbidden) between the candidate gene and each viral
# protein, kept when >= 7 residues long at >= 70% identity.
#
# Inputs : results/<VERSION>/07_mimicry_robustz/{10_candidate_virus,11_windows}.csv
#          Hit_lists_robust_z/hits_robust_z_gt15.xlsx
# Output : results/<VERSION>/07_mimicry_robustz/<GENE>_viral_similarity.xlsx
# Run from the project root:  Rscript analyses/07_mimicry/06_candidate_workbook.R <GENE>
# =============================================================================

suppressPackageStartupMessages({library(data.table); library(readxl)})

GENE    <- commandArgs(trailingOnly = TRUE)[1]  # the candidate gene, given on the command line
stopifnot("Give the candidate gene as the first argument" = !is.na(GENE))
VERSION <- "v0"
OUT     <- file.path("results", VERSION, "07_mimicry_robustz")

cv <- fread(file.path(OUT, "10_candidate_virus.csv"))[gene == GENE]
wd <- fread(file.path(OUT, "11_windows.csv"))[gene == GENE]

# --- who was hit on the array ------------------------------------------------
hits <- as.data.table(read_excel("Hit_lists_robust_z/hits_robust_z_gt15.xlsx", "hits"))
pp   <- as.data.table(read_excel("Hit_lists_robust_z/hits_robust_z_gt15.xlsx", "per_protein"))
g    <- hits[gene == GENE]
samples <- g[, .(n_spots_hit = uniqueN(spot_id), max_robust_z = max(robust_z)),
             by = .(sample, subject, group)][order(group, -max_robust_z)]

# --- one row per viral protein the candidate gene resembles ------------------------------
# One row per viral protein, not per virus: the alignment is run against each
# viral protein separately, so a virus with many proteins appears many times.
similarity <- wd[order(-score)][, .(
  viral_protein = viral_name, virus, viral_accession = viral_acc,
  similarity_score = score, aligned_length = len, pct_identity = round(pid, 1),
  human_peptide = human_pep, viral_peptide = viral_pep,
  low_complexity = !complex)]

readme <- data.frame(item = c(
  "Protein", "Accession", "Length", "Array result", "Cases hit", "Controls hit",
  "Viral database", "similarity_score", "Rows", "low_complexity", "Caveat", "Seed"),
  description = c(
  GENE,
  unique(cv$uniprot),
  sprintf("%d aa", max(wd$human_start) + max(wd$len)),
  "robust z > 15 on the filtered raw log2 MFI; a protein is hit in a sample if any of its spots is",
  sprintf("%d (%.1f%% of cases)", pp[protein == GENE, n_cases_hit], pp[protein == GENE, pct_cases_hit]),
  sprintf("%d (%.1f%% of controls)", pp[protein == GENE, n_controls_hit], pp[protein == GENE, pct_controls_hit]),
  "UniProt reviewed proteins of viruses with host Homo sapiens, de-duplicated by sequence: 5,869 proteins",
  "PAM30 score of the best ungapped local alignment between the candidate gene and that viral protein, kept when >= 7 residues at >= 70% identity. Higher = more similar.",
  sprintf("%d of 5,869 viral proteins cleared the threshold. One row each, best first; a virus appears once per protein it has.",
          nrow(similarity)),
  "TRUE when the human peptide has < 4 distinct residues or is > 50% one residue: a compositional match (e.g. a glutamate run), not an epitope-like one",
  "No baseline: at this threshold most human proteins match most human viruses, so a high row count here is not evidence of mimicry on its own.",
  "20261112"))

writexl::write_xlsx(
  list(README = readme, similarity = as.data.frame(similarity),
       samples = as.data.frame(samples)),
  file.path(OUT, sprintf("%s_viral_similarity.xlsx", GENE)))

cat(sprintf("%s: %d viral proteins above threshold, hit in %d cases / %d controls -> %s\n",
            GENE, nrow(similarity),
            pp[protein == GENE, n_cases_hit], pp[protein == GENE, n_controls_hit],
            file.path(OUT, sprintf("%s_viral_similarity.xlsx", GENE))))
