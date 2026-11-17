# =============================================================================
# 07 MIMICRY, step 2  --  shared short peptides between hits and viral proteins
# =============================================================================
# Question: do proteins targeted by antibodies in CASES share short identical
# peptide stretches (k-mers) with proteins of human viruses more than
# comparable proteins do?
#
# 1. Robust z per sample, (x - sample median) / sample MAD, on the filtered raw
#    log2 MFI. A spot is hit in a sample if robust z > CUTOFF. Per UniProt
#    accession (a protein / isoform on the array), count the cases and the
#    controls in which any of its spots is hit.
# 2. Protein sets, fixed before looking at any viral match:
#      case      hit in >= MIN_CASES cases and in no control
#      control   hit in >= MIN_CONTROLS controls and in no case
#      shared    hit in >= MIN_CASES cases and >= MIN_CONTROLS controls
#                ("sticky" proteins, high in both groups)
#      background every other array protein with a sequence
# 3. For k in K_VALUES, every k-mer of every array protein is looked up in the
#    k-mers of the reviewed proteins of viruses with a human host. k-mers with
#    fewer than MIN_DISTINCT_AA different residues (low complexity) or with
#    non-standard residues are ignored.
#    Per protein: number of distinct shared k-mers, and shared k-mers per 100
#    residues (density).
# 4. Each set is compared with NDRAW random sets of background proteins drawn
#    to match its length distribution (same length decile, one-for-one).
#    Empirical one-sided p = P(null >= observed). The direct case against
#    control permutation is missing (see the end of this file).
#    Done for all viruses and for PRIORITY_VIRUSES only.
#
# Inputs : data/reference/*.fasta  (01_download_sequences.R)
# Outputs: results/<VERSION>/07_mimicry/
# Run from the project root:  Rscript analyses/07_mimicry/02_kmer_mimicry.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

VERSION   <- "v0"
RAW_FILE  <- "raw_log2_mfi.csv"
REF_DIR   <- file.path("data", "reference")
OUT       <- file.path("results", VERSION, "07_mimicry")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

CUTOFF          <- 15
MIN_CASES       <- 3
MIN_CONTROLS    <- 2      # about the same fraction of controls as MIN_CASES is of cases
K_VALUES        <- 5:8
K_MAIN          <- 6      # reported in the figure and the candidate table
MIN_DISTINCT_AA <- 3
NDRAW           <- 2000
SEED            <- 20261112
set.seed(SEED)

# Viruses named in advance as of interest (matched on the OS= field)
PRIORITY_VIRUSES <- c(
  "HSV-1"     = "simplex virus (type )?1|herpesvirus 1\\b",
  "CMV"       = "cytomegalovirus|herpesvirus 5\\b",
  "EBV"       = "Epstein-Barr|herpesvirus 4\\b",
  "HHV-6"     = "herpesvirus 6",
  "Influenza" = "Influenza [AB] virus")

COLOURS <- c(case = "#CC6677", control = "#4477AA", shared = "#999933", background = "grey60")

# -----------------------------------------------------------------------------
# 1. Hits per protein
# -----------------------------------------------------------------------------
raw  <- utils::read.csv(RAW_FILE, stringsAsFactors = FALSE)
samp <- grep("^S_", colnames(raw), value = TRUE)
is_case <- grepl("A$", samp)
X <- as.matrix(raw[, samp])
Z <- sweep(sweep(X, 2, apply(X, 2, stats::median, na.rm = TRUE), "-"),
           2, apply(X, 2, stats::mad, na.rm = TRUE), "/")
H <- Z > CUTOFF; H[is.na(H)] <- FALSE

parts <- strsplit(raw$Name, "|", fixed = TRUE)
spot <- data.table(
  spot_id = raw$ID,
  gene    = vapply(parts, function(x) if (length(x) > 0) trimws(x[1]) else NA_character_, ""),
  accession = vapply(parts, function(x) if (length(x) > 1) trimws(x[2]) else NA_character_, ""))
spot <- spot[!is.na(accession) & accession != "NA"]
H <- H[match(spot$spot_id, raw$ID), , drop = FALSE]

# any spot of the accession hit in a sample
acc_f <- factor(spot$accession)
Hacc  <- rowsum(H * 1L, acc_f) > 0
prot <- data.table(accession = rownames(Hacc),
                   n_cases_hit = rowSums(Hacc[, is_case, drop = FALSE]),
                   n_controls_hit = rowSums(Hacc[, !is_case, drop = FALSE]))
prot <- merge(prot, spot[, .(gene = gene[1], spots = paste(spot_id, collapse = ";")), by = accession],
              by = "accession")
prot[, set := fifelse(n_cases_hit >= MIN_CASES & n_controls_hit == 0, "case",
              fifelse(n_controls_hit >= MIN_CONTROLS & n_cases_hit == 0, "control",
              fifelse(n_cases_hit >= MIN_CASES & n_controls_hit >= MIN_CONTROLS, "shared", "background")))]

# -----------------------------------------------------------------------------
# 2. Sequences
# -----------------------------------------------------------------------------
read_fasta <- function(f) {
  s <- Biostrings::readAAStringSet(f)
  h <- names(s)
  data.table(acc = sub("^[a-z]+[|]([^|]+)[|].*$", "\\1", h),
             os  = sub("^.* OS=(.*?) OX=.*$", "\\1", h),
             seq = as.character(s))
}
human <- rbind(read_fasta(file.path(REF_DIR, "human_reviewed_isoforms.fasta")),
               read_fasta(file.path(REF_DIR, "human_array_extra.fasta")))
human <- unique(human, by = "acc")
viral <- read_fasta(file.path(REF_DIR, "viral_human_host_reviewed.fasta"))

# exact accession, else the canonical sequence of a retired isoform accession
prot[, seq_acc := fifelse(accession %in% human$acc, accession,
                  fifelse(sub("-[0-9]+$", "", accession) %in% human$acc, sub("-[0-9]+$", "", accession),
                          NA_character_))]
prot[, sequence := human$seq[match(seq_acc, human$acc)]]
cat(sprintf("Array proteins: %d | with sequence: %d (%d via canonical) | no sequence: %d\n",
            nrow(prot), sum(!is.na(prot$sequence)), sum(prot$seq_acc != prot$accession, na.rm = TRUE),
            sum(is.na(prot$sequence))))
prot <- prot[!is.na(sequence)]
prot[, length := nchar(sequence)]
print(prot[, .N, by = set][order(set)])

viral[, priority := NA_character_]
for (v in names(PRIORITY_VIRUSES))
  viral[is.na(priority) & grepl(PRIORITY_VIRUSES[[v]], os, ignore.case = TRUE), priority := v]
cat(sprintf("Viral proteins: %d from %d virus names; priority viruses: %s\n",
            nrow(viral), uniqueN(viral$os),
            paste(sprintf("%s %d", names(PRIORITY_VIRUSES),
                          vapply(names(PRIORITY_VIRUSES), function(v) sum(viral$priority == v, na.rm = TRUE), 1L)),
                  collapse = ", ")))

# -----------------------------------------------------------------------------
# 3. k-mer matching
# -----------------------------------------------------------------------------
kmers_of <- function(s, k) {
  L <- nchar(s); if (L < k) return(character(0))
  substring(s, seq_len(L - k + 1), k:L)
}
keep_kmer <- function(km, k) {
  ok <- !grepl("[^ACDEFGHIKLMNPQRSTVWY]", km)
  ok[ok] <- vapply(strsplit(km[ok], "", fixed = TRUE), function(x) length(unique(x)) >= MIN_DISTINCT_AA, TRUE)
  ok
}

per_protein <- list(); match_rows <- list()
for (k in K_VALUES) {
  t0 <- Sys.time()
  vk <- viral[, .(kmer = kmers_of(seq, k), pos = seq_len(max(nchar(seq) - k + 1, 0))),
              by = .(viral_acc = acc, os, priority)]
  vk <- vk[keep_kmer(kmer, k)]
  v_all <- unique(vk$kmer); v_pri <- unique(vk[!is.na(priority), kmer])

  res <- prot[, {
    km <- unique(kmers_of(sequence, k)); km <- km[keep_kmer(km, k)]
    sh <- km[km %chin% v_all]
    .(k = k, n_kmers = length(km), n_shared = length(sh),
      n_shared_priority = sum(sh %chin% v_pri))
  }, by = .(accession, gene, set, length)]
  res[, density := 100 * n_shared / pmax(n_kmers, 1)]
  res[, density_priority := 100 * n_shared_priority / pmax(n_kmers, 1)]
  per_protein[[as.character(k)]] <- res

  if (k == K_MAIN) {
    hk <- prot[set %in% c("case", "control"), .(kmer = kmers_of(sequence, k),
                                                 human_pos = seq_len(length - k + 1)),
               by = .(accession, gene, set, n_cases_hit, n_controls_hit)]
    hk <- hk[keep_kmer(kmer, k)]
    match_rows <- merge(hk, vk, by = "kmer", allow.cartesian = TRUE)
  }
  cat(sprintf("k = %d: %s viral k-mers, %.0f s\n", k, format(length(v_all), big.mark = ","),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
pp <- rbindlist(per_protein)
fwrite(pp, file.path(OUT, "kmer_per_protein.csv"))

# -----------------------------------------------------------------------------
# 4. Sets versus length-matched background, and case versus control
# -----------------------------------------------------------------------------
bg_len  <- prot[set == "background", length]
breaks  <- unique(stats::quantile(bg_len, seq(0, 1, 0.1)))
len_bin <- function(L) findInterval(L, breaks, rightmost.closed = TRUE, all.inside = TRUE)

stats_rows <- list(); null_rows <- list()
for (k in K_VALUES) {
  r  <- pp[k == get("k", envir = list2env(list(k = k)))]
  r  <- pp[pp$k == k]
  bg <- r[set == "background"]; bg[, bin := len_bin(length)]
  bg_idx <- split(seq_len(nrow(bg)), bg$bin)
  for (s in c("case", "control", "shared")) {
    obs <- r[set == s]; if (!nrow(obs)) next
    bins <- as.character(len_bin(obs$length))
    for (metric in c("density", "density_priority")) {
      any_col <- if (metric == "density") "n_shared" else "n_shared_priority"
      o_mean <- mean(obs[[metric]]); o_any <- mean(obs[[any_col]] > 0)
      draws <- replicate(NDRAW, {
        i <- vapply(bins, function(b) { v <- bg_idx[[b]]; v[sample.int(length(v), 1)] }, 1L)
        c(mean(bg[[metric]][i]), mean(bg[[any_col]][i] > 0))
      })
      stats_rows[[length(stats_rows) + 1]] <- data.table(
        k = k, set = s, viruses = if (metric == "density") "all" else "priority", n_proteins = nrow(obs),
        obs_density = o_mean, null_density = mean(draws[1, ]),
        ratio_density = o_mean / mean(draws[1, ]),
        p_density = (sum(draws[1, ] >= o_mean) + 1) / (NDRAW + 1),
        obs_frac_any = o_any, null_frac_any = mean(draws[2, ]),
        p_frac_any = (sum(draws[2, ] >= o_any) + 1) / (NDRAW + 1))
    }
  }
}
# shortcut: the file was cut off here on its branch. The end below was rebuilt by Jack.
# It only closes the loops and writes the tables already built. The direct case
# against control permutation and the figure named in the header were lost, and
# must be restored by the author before this step is reported.
sets_vs_background <- rbindlist(stats_rows)
fwrite(sets_vs_background, file.path(OUT, "kmer_sets_vs_background.csv"))
print(sets_vs_background)
fwrite(match_rows, file.path(OUT, sprintf("kmer_matches_k%d.csv", K_MAIN)))
message("Done. Outputs in ", normalizePath(OUT))
