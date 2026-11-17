#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Viral mimicry screen for CSF IgG protein-array autoantigens
#
# Stages:
#   1. Select case-enriched candidate antigens from the array results
#   2. Build a matched background set from the same array
#   3. Retrieve protein sequences from UniProt
#   4. Tile into overlapping peptides
#   5. BLAST against a human-virus protein database
#   6. Filter hits on biological criteria (not E-value)
#   7. Test enrichment against the matched background and composition-shuffled nulls
#
# External requirements: NCBI BLAST+ (makeblastdb, blastp) on PATH,
# and a viral FASTA (see PREPARE_DB notes at the bottom of this file).
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(readr)
  library(Biostrings)   # BiocManager::install("Biostrings")
})

# ===========================================================================
# CONFIG
# ===========================================================================

cfg <- list(
  # --- inputs ---
  xlsx            = "hits_robust_z_gt15.xlsx",
  viral_fasta     = "viral_human.faa",     # see PREPARE_DB at bottom
  outdir          = "mimicry_out",

  # --- cohort sizes (from the README sheet) ---
  n_cases         = 41L,
  n_controls      = 23L,

  # --- stage 1: candidate selection ---
  # Candidates must pass BOTH the FDR threshold and the minimum difference in
  # hit rate. If fewer than min_candidates survive, fall back to the top N by
  # difference (set fallback_top_n = 0 to disable the fallback).
  fdr_threshold   = 0.10,
  min_delta_pct   = 20,     # (% cases hit) - (% controls hit)
  min_cases_hit   = 6L,     # ignore antigens hit in only a handful of cases
  max_ctrl_pct    = 50,     # drop spots that are high in half the controls
  fallback_top_n  = 40L,
  candidate_override = NULL,  # e.g. c("GENEA","GENEB") to bypass stage 1

  # --- stage 2: matched background ---
  n_background_per_candidate = 10L,  # background antigens drawn per candidate
  length_tolerance = 0.25,           # +/- 25% of candidate length
  composition_metric_cutoff = 0.08,  # max Euclidean distance in aa frequency

  # --- stage 4: tiling ---
  tile_width      = 15L,
  tile_step       = 1L,

  # --- stage 5: BLAST ---
  blastp_bin      = "blastp",
  makeblastdb_bin = "makeblastdb",
  threads         = 8L,

  # --- stage 6: hit filtering ---
  min_align_len   = 7L,     # contiguous residues
  min_pident      = 70,     # % identity over the alignment
  allow_gaps      = FALSE,

  # --- stage 7: nulls ---
  n_shuffles      = 200L,   # composition-preserving shuffles per candidate
  seed            = 1L
)

set.seed(cfg$seed)
dir.create(cfg$outdir, showWarnings = FALSE, recursive = TRUE)
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# ===========================================================================
# STAGE 1 — candidate selection
# ===========================================================================

msg("Stage 1: selecting candidate antigens")

per_protein <- read_excel(cfg$xlsx, sheet = "per_protein")
per_spot    <- read_excel(cfg$xlsx, sheet = "per_spot")

# Map gene symbol -> a usable UniProt accession. per_protein has no accession
# column, so take it from per_spot, preferring the spot with the largest
# case-control difference, and preferring canonical over isoform accessions.
acc_map <- per_spot %>%
  filter(!is.na(uniprot), uniprot != "NA") %>%
  mutate(
    delta      = pct_cases_hit - pct_controls_hit,
    is_isoform = str_detect(uniprot, "-"),
    canonical  = str_remove(uniprot, "-\\d+$")
  ) %>%
  arrange(gene, is_isoform, desc(delta)) %>%
  group_by(gene) %>%
  slice(1) %>%
  ungroup() %>%
  select(gene, uniprot, canonical)

# Spots on HuProt that are not human autoantigens (viral/bacterial controls,
# tag-only spots). Exclude them from both candidates and background.
control_spot_pattern <- regex(
  "hep b|hep c|ebna|hsv|cmv|influenza|^gst$|^his[- ]?tag|biotin|igg control|empty",
  ignore_case = TRUE
)

prot <- per_protein %>%
  rename(gene = protein) %>%
  left_join(acc_map, by = "gene") %>%
  mutate(
    delta         = pct_cases_hit - pct_controls_hit,
    is_ctrl_spot  = str_detect(gene, control_spot_pattern),
    n_cases_miss  = cfg$n_cases - n_cases_hit,
    n_ctrl_miss   = cfg$n_controls - n_controls_hit
  )

# Fisher's exact test per antigen: hit/not-hit x case/control.
# One-sided (greater) because the hypothesis is case-enrichment.
fisher_p <- function(a, b, c_, d) {
  fisher.test(matrix(c(a, b, c_, d), nrow = 2), alternative = "greater")$p.value
}

prot <- prot %>%
  mutate(
    p_fisher = pmap_dbl(
      list(n_cases_hit, n_cases_miss, n_controls_hit, n_ctrl_miss),
      fisher_p
    ),
    q_fdr = p.adjust(p_fisher, method = "BH")
  ) %>%
  arrange(p_fisher)

write_csv(prot, file.path(cfg$outdir, "01_antigen_enrichment_stats.csv"))

if (!is.null(cfg$candidate_override)) {
  candidates <- prot %>% filter(gene %in% cfg$candidate_override)
  msg("  using ", nrow(candidates), " user-supplied candidates")
} else {
  candidates <- prot %>%
    filter(
      !is_ctrl_spot,
      !is.na(uniprot),
      q_fdr            <= cfg$fdr_threshold,
      delta            >= cfg$min_delta_pct,
      n_cases_hit      >= cfg$min_cases_hit,
      pct_controls_hit <= cfg$max_ctrl_pct
    )

  if (nrow(candidates) < 5 && cfg$fallback_top_n > 0) {
    msg("  only ", nrow(candidates), " passed FDR; falling back to top ",
        cfg$fallback_top_n, " by case-control difference")
    candidates <- prot %>%
      filter(!is_ctrl_spot, !is.na(uniprot),
             n_cases_hit >= cfg$min_cases_hit,
             pct_controls_hit <= cfg$max_ctrl_pct) %>%
      arrange(desc(delta)) %>%
      slice_head(n = cfg$fallback_top_n)
  }
  msg("  ", nrow(candidates), " candidate antigens selected")
}

write_csv(candidates, file.path(cfg$outdir, "01_candidates.csv"))
stopifnot(nrow(candidates) > 0)

# ===========================================================================
# STAGE 3a — sequence retrieval (needed before background matching)
# ===========================================================================

fetch_uniprot_fasta <- function(accessions, cache = file.path(cfg$outdir, "seq_cache")) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  seqs <- character(0)

  for (acc in unique(accessions)) {
    f <- file.path(cache, paste0(acc, ".fasta"))
    if (!file.exists(f)) {
      url <- sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", acc)
      ok <- tryCatch({
        download.file(url, f, quiet = TRUE); TRUE
      }, error = function(e) FALSE, warning = function(w) FALSE)

      # Isoform accessions sometimes 404; fall back to the canonical entry.
      if ((!ok || file.size(f) < 10) && str_detect(acc, "-")) {
        base <- str_remove(acc, "-\\d+$")
        url2 <- sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", base)
        ok <- tryCatch({
          download.file(url2, f, quiet = TRUE); TRUE
        }, error = function(e) FALSE, warning = function(w) FALSE)
      }
      if (!ok || !file.exists(f) || file.size(f) < 10) {
        warning("could not retrieve ", acc); next
      }
      Sys.sleep(0.15)   # be polite to the UniProt API
    }
    s <- tryCatch(readAAStringSet(f), error = function(e) NULL)
    if (!is.null(s) && length(s) > 0) {
      v <- as.character(s[1]); names(v) <- acc
      seqs <- c(seqs, v)
    }
  }
  AAStringSet(seqs)
}

msg("Stage 3a: retrieving candidate sequences from UniProt")
cand_seqs <- fetch_uniprot_fasta(candidates$uniprot)
msg("  retrieved ", length(cand_seqs), " / ", nrow(candidates))

# ===========================================================================
# STAGE 2 — matched background set
# ===========================================================================
# Background = array proteins that are NOT case-enriched, matched to each
# candidate on sequence length and amino-acid composition. This is the
# comparison that makes any downstream match rate interpretable.

msg("Stage 2: building matched background set")

bg_pool <- prot %>%
  filter(
    !is_ctrl_spot,
    !is.na(uniprot),
    !gene %in% candidates$gene,
    p_fisher > 0.5,          # clearly not case-enriched
    abs(delta) < 10
  )

# Retrieving every pool member is wasteful; sample a generous superset first.
set.seed(cfg$seed)
pool_sample <- bg_pool %>%
  slice_sample(n = min(nrow(bg_pool),
                       nrow(candidates) * cfg$n_background_per_candidate * 6))

msg("  retrieving ", nrow(pool_sample), " background sequences")
pool_seqs <- fetch_uniprot_fasta(pool_sample$uniprot)

aa_freq <- function(xss) {
  f <- alphabetFrequency(xss, baseOnly = FALSE, as.prob = TRUE)
  f[, AA_STANDARD, drop = FALSE]
}

cand_f <- aa_freq(cand_seqs); pool_f <- aa_freq(pool_seqs)
cand_len <- width(cand_seqs); pool_len <- width(pool_seqs)

match_background <- function(i) {
  len_ok <- abs(pool_len - cand_len[i]) <= cfg$length_tolerance * cand_len[i]
  if (!any(len_ok)) return(character(0))
  d <- sqrt(rowSums((sweep(pool_f, 2, cand_f[i, ], "-"))^2))
  d[!len_ok] <- Inf
  ok <- which(d <= cfg$composition_metric_cutoff)
  if (length(ok) == 0) ok <- order(d)[seq_len(min(cfg$n_background_per_candidate, length(d)))]
  names(pool_seqs)[head(ok[order(d[ok])], cfg$n_background_per_candidate)]
}

bg_ids <- unique(unlist(map(seq_along(cand_seqs), match_background)))
bg_seqs <- pool_seqs[names(pool_seqs) %in% bg_ids]
msg("  matched ", length(bg_seqs), " background antigens")

writeXStringSet(cand_seqs, file.path(cfg$outdir, "02_candidates.faa"))
writeXStringSet(bg_seqs,   file.path(cfg$outdir, "02_background.faa"))

# ===========================================================================
# STAGE 4 — tiling
# ===========================================================================

tile_proteins <- function(xss, width = cfg$tile_width, step = cfg$tile_step) {
  out <- map(seq_along(xss), function(i) {
    s <- xss[[i]]; id <- names(xss)[i]
    if (length(s) < width) return(NULL)
    starts <- seq(1L, length(s) - width + 1L, by = step)
    v <- as.character(Views(s, start = starts, width = width))
    names(v) <- sprintf("%s|%d-%d", id, starts, starts + width - 1L)
    v
  })
  AAStringSet(unlist(compact(out)))
}

msg("Stage 4: tiling into ", cfg$tile_width, "-mers")
cand_tiles <- tile_proteins(cand_seqs)
bg_tiles   <- tile_proteins(bg_seqs)
msg("  ", length(cand_tiles), " candidate tiles, ", length(bg_tiles), " background tiles")

# Composition-preserving shuffles of the candidate proteins
msg("  generating ", cfg$n_shuffles, " shuffled replicates")
shuffle_seq <- function(s) paste(sample(strsplit(as.character(s), "")[[1]]), collapse = "")
shuf <- map(seq_len(cfg$n_shuffles), function(k) {
  v <- vapply(seq_along(cand_seqs), function(i) shuffle_seq(cand_seqs[[i]]), character(1))
  names(v) <- sprintf("%s|shuf%03d", names(cand_seqs), k)
  v
})
shuf_seqs  <- AAStringSet(unlist(shuf))
shuf_tiles <- tile_proteins(shuf_seqs)
msg("  ", length(shuf_tiles), " shuffled tiles")

f_cand <- file.path(cfg$outdir, "04_cand_tiles.faa")
f_bg   <- file.path(cfg$outdir, "04_bg_tiles.faa")
f_shuf <- file.path(cfg$outdir, "04_shuf_tiles.faa")
writeXStringSet(cand_tiles, f_cand)
writeXStringSet(bg_tiles,   f_bg)
writeXStringSet(shuf_tiles, f_shuf)

# ===========================================================================
# STAGE 5 — BLAST
# ===========================================================================

db_prefix <- file.path(cfg$outdir, "viraldb")

if (!file.exists(paste0(db_prefix, ".pin")) &&
    !file.exists(paste0(db_prefix, ".pdb"))) {
  msg("Stage 5: building BLAST database")
  stopifnot(file.exists(cfg$viral_fasta))
  system2(cfg$makeblastdb_bin,
          c("-in", shQuote(cfg$viral_fasta), "-dbtype", "prot",
            "-parse_seqids", "-out", shQuote(db_prefix)))
}

blast_cols <- c("qseqid","sseqid","pident","length","mismatch","gapopen",
                "qstart","qend","sstart","send","evalue","bitscore","qseq","sseq")

run_blastp <- function(query_fasta, out_tsv) {
  if (file.exists(out_tsv) && file.size(out_tsv) > 0) {
    msg("  reusing ", basename(out_tsv)); return(invisible(NULL))
  }
  msg("  blastp: ", basename(query_fasta))
  args <- c(
    "-task", "blastp-short",
    "-query", shQuote(query_fasta),
    "-db", shQuote(db_prefix),
    "-matrix", "PAM30",
    "-word_size", "2",
    "-gapopen", "9", "-gapextend", "1",
    "-threshold", "11",
    "-evalue", "200000",
    "-comp_based_stats", "0",
    "-seg", "no",
    "-max_target_seqs", "5000",
    "-num_threads", as.character(cfg$threads),
    "-outfmt", shQuote(paste("6", paste(blast_cols, collapse = " "))),
    "-out", shQuote(out_tsv)
  )
  status <- system2(cfg$blastp_bin, args)
  if (status != 0) stop("blastp failed on ", query_fasta)
}

f_cand_hits <- file.path(cfg$outdir, "05_cand_hits.tsv")
f_bg_hits   <- file.path(cfg$outdir, "05_bg_hits.tsv")
f_shuf_hits <- file.path(cfg$outdir, "05_shuf_hits.tsv")

run_blastp(f_cand, f_cand_hits)
run_blastp(f_bg,   f_bg_hits)
run_blastp(f_shuf, f_shuf_hits)

read_hits <- function(p) {
  if (!file.exists(p) || file.size(p) == 0) {
    return(tibble(!!!setNames(rep(list(character(0)), length(blast_cols)), blast_cols)))
  }
  read_tsv(p, col_names = blast_cols, show_col_types = FALSE, progress = FALSE)
}

# ===========================================================================
# STAGE 6 — biological filtering
# ===========================================================================

msg("Stage 6: filtering hits")

filter_hits <- function(df) {
  if (nrow(df) == 0) return(df)
  out <- df %>%
    filter(length >= cfg$min_align_len, pident >= cfg$min_pident)
  if (!cfg$allow_gaps) out <- out %>% filter(gapopen == 0)
  out
}

# Collapse overlapping tiles of the same protein hitting the same viral
# protein at consecutive offsets into one mimicry region.
collapse_regions <- function(df) {
  if (nrow(df) == 0) return(df)
  # Tile IDs are "<antigen>|<start>-<end>", and the antigen may itself contain
  # a "|" (shuffled replicates are "<acc>|shufNNN"), so split on the LAST field.
  df %>%
    mutate(
      tile_range  = str_extract(qseqid, "[^|]+$"),
      antigen     = str_remove(qseqid, "\\|[^|]+$"),
      tile_start  = as.integer(str_extract(tile_range, "^\\d+")),
      prot_start  = tile_start + qstart - 1L,
      prot_end    = tile_start + qend   - 1L
    ) %>%
    arrange(antigen, sseqid, prot_start) %>%
    group_by(antigen, sseqid) %>%
    mutate(region = cumsum(prot_start > lag(cummax(prot_end), default = -1L))) %>%
    group_by(antigen, sseqid, region) %>%
    summarise(
      region_start   = min(prot_start),
      region_end     = max(prot_end),
      best_pident    = max(pident),
      best_len       = max(length),
      best_bitscore  = max(bitscore),
      n_tiles        = n(),
      human_peptide  = qseq[which.max(bitscore)],
      viral_peptide  = sseq[which.max(bitscore)],
      .groups = "drop"
    )
}

cand_regions <- read_hits(f_cand_hits) %>% filter_hits() %>% collapse_regions()
bg_regions   <- read_hits(f_bg_hits)   %>% filter_hits() %>% collapse_regions()
shuf_regions <- read_hits(f_shuf_hits) %>% filter_hits() %>% collapse_regions()

write_csv(cand_regions, file.path(cfg$outdir, "06_candidate_mimicry_regions.csv"))
msg("  ", nrow(cand_regions), " candidate mimicry regions")

# ===========================================================================
# STAGE 7 — enrichment testing
# ===========================================================================

msg("Stage 7: enrichment vs nulls")

# Per-protein normalised match rate: regions per 100 residues
rate_table <- function(regions, seqs, label) {
  base <- tibble(antigen = names(seqs), len = width(seqs))
  regions %>%
    count(antigen, name = "n_regions") %>%
    right_join(base, by = "antigen") %>%
    mutate(n_regions = coalesce(n_regions, 0L),
           rate = 100 * n_regions / len,
           set  = label)
}

cand_rate <- rate_table(cand_regions, cand_seqs, "candidate")
bg_rate   <- rate_table(bg_regions,   bg_seqs,   "background")

# Shuffled replicates: collapse per replicate to a mean rate
shuf_rate <- rate_table(shuf_regions, shuf_seqs, "shuffled") %>%
  separate(antigen, into = c("parent", "rep"), sep = "\\|", fill = "right")

write_csv(bind_rows(cand_rate, bg_rate), file.path(cfg$outdir, "07_match_rates.csv"))

# Test 1: candidates vs matched background (permutation on the labels)
obs_diff <- mean(cand_rate$rate) - mean(bg_rate$rate)
pooled   <- c(cand_rate$rate, bg_rate$rate)
n_c      <- nrow(cand_rate)
perm     <- replicate(10000, {
  idx <- sample(length(pooled), n_c)
  mean(pooled[idx]) - mean(pooled[-idx])
})
p_bg <- (sum(perm >= obs_diff) + 1) / (length(perm) + 1)

# Test 2: candidates vs their own composition-preserving shuffles
rep_means <- shuf_rate %>% group_by(rep) %>% summarise(m = mean(rate), .groups = "drop")
p_shuf <- (sum(rep_means$m >= mean(cand_rate$rate)) + 1) / (nrow(rep_means) + 1)

overall <- tibble(
  mean_rate_candidates = mean(cand_rate$rate),
  mean_rate_background = mean(bg_rate$rate),
  mean_rate_shuffled   = mean(rep_means$m),
  p_vs_background      = p_bg,
  p_vs_shuffled        = p_shuf
)
write_csv(overall, file.path(cfg$outdir, "07_overall_enrichment.csv"))
print(overall)

# Per-virus breakdown: is any single virus driving the signal?
virus_of <- function(sseqid) {
  # UniProt FASTA headers: sp|P03129|VE7_HPV16 -> take the OS field if the DB
  # was built with -parse_seqids, else fall back to the mnemonic suffix.
  str_extract(sseqid, "[^|]+$")
}

per_virus <- bind_rows(
  cand_regions %>% mutate(set = "candidate"),
  bg_regions   %>% mutate(set = "background")
) %>%
  mutate(virus = virus_of(sseqid)) %>%
  count(set, virus) %>%
  pivot_wider(names_from = set, values_from = n, values_fill = 0) %>%
  mutate(
    per_prot_cand = candidate  / length(cand_seqs),
    per_prot_bg   = background / length(bg_seqs),
    ratio         = (per_prot_cand + 0.01) / (per_prot_bg + 0.01)
  ) %>%
  arrange(desc(ratio))

write_csv(per_virus, file.path(cfg$outdir, "07_per_virus.csv"))
print(head(per_virus, 20))

# ---------------------------------------------------------------------------
# Shortlist for wet-lab follow-up
# ---------------------------------------------------------------------------

shortlist <- cand_regions %>%
  left_join(tibble(antigen = names(cand_seqs)) %>%
              left_join(candidates %>% select(uniprot, gene, delta, q_fdr),
                        by = c("antigen" = "uniprot")),
            by = "antigen") %>%
  arrange(desc(best_bitscore), desc(best_pident)) %>%
  select(gene, antigen, region_start, region_end, human_peptide, viral_peptide,
         sseqid, best_pident, best_len, best_bitscore, delta, q_fdr)

write_csv(shortlist, file.path(cfg$outdir, "08_shortlist.csv"))
msg("Done. Outputs in ", normalizePath(cfg$outdir))
msg("Next: cross-reference 08_shortlist.csv against IEDB, and check solvent")
msg("accessibility of each human region in the AlphaFold model before ordering peptides.")

# ===========================================================================
# PREPARE_DB — run once, outside this script
# ===========================================================================
# 1. Swiss-Prot viral proteins:
#    curl -o viral_sp.faa.gz 'https://rest.uniprot.org/uniprotkb/stream?query=(taxonomy_id:10239)%20AND%20(reviewed:true)&format=fasta&compressed=true'
#    gunzip viral_sp.faa.gz
#
# 2. Restrict to human-infecting viruses using Virus-Host DB
#    (https://www.genome.jp/virushostdb/ -> virushostdb.tsv), keeping virus
#    taxids whose host list contains 9606, then filtering viral_sp.faa on the
#    OX= field in each header. Save as viral_human.faa.
#
# 3. If you use RefSeq viral instead, collapse near-identical strains first:
#    mmseqs easy-cluster viral.faa clu tmp --min-seq-id 0.9 -c 0.8
# ===========================================================================
