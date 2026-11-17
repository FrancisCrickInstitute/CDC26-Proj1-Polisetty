# =============================================================================
# 07 MIMICRY, step 3  --  do the case-enriched hits (robust z > 15) resemble
#                         proteins of human-infecting viruses?
# =============================================================================
# Question: do the antigens targeted more often in cases share short identical
# peptides with human-virus proteins MORE THAN comparable human proteins do?
#
# The comparison is on the protein side. A long, low-complexity or
# compositionally unusual protein shares more peptides with anything, so the
# candidates are compared with array proteins that are NOT case-enriched,
# drawn to match the candidates' length distribution. The viral database is
# the same for both sides.
#
# 1. Candidates: from hits_robust_z_gt15.xlsx, proteins that are
#      - hit in >= MIN_CASES_HIT cases,
#      - (% cases hit) - (% controls hit) >= MIN_DELTA_PCT,
#      - hit in <= MAX_CTRL_PCT of controls, and
#      - not a HuProt control / tag spot.
#    A one-sided Fisher p and its BH q are recorded but not used as a gate
#    (see MAX_Q). Fixed before any viral sequence is looked at.
# 2. Background: array proteins with a sequence that are not candidates and
#    not case-enriched (one-sided Fisher p > BG_MIN_P and |delta| < BG_MAX_DELTA).
#    "Sticky" proteins hit in both groups stay in, so general immunogenicity
#    is part of the comparison rather than a confounder.
# 3. Sequences from data/reference/ (analyses/07_mimicry/01_download_sequences.R).
#    The viral set is de-duplicated by sequence, so near-identical strains of
#    the same virus are not counted repeatedly.
# 4. For each k in K_VALUES, every distinct k-mer of a protein (standard
#    residues only, >= MIN_DISTINCT_AA different residues) is looked up in the
#    human-host viral k-mers. Per protein: distinct shared k-mers, and shared
#    k-mers as a % of its own k-mers (density).
# 5. Test: candidates vs NDRAW length-decile-matched background sets of the
#    same size. Empirical one-sided p on the set mean density and on the
#    fraction of proteins with any shared k-mer.
#    RUN_DECOY_VIRUSES adds a second, virus-side control: the same candidates
#    matched against a residue-matched set of viruses that do not infect
#    primates.
#
# Inputs : Hit_lists_robust_z/hits_robust_z_gt15.xlsx
#          data/reference/*.fasta   (step 1)
# Outputs: results/<VERSION>/07_mimicry_robustz/
# Run from the project root:  Rscript analyses/07_mimicry/03_robust_z_mimicry.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

VERSION  <- "v0"
HIT_XLSX <- file.path("Hit_lists_robust_z", "hits_robust_z_gt15.xlsx")
REF_DIR  <- file.path("data", "reference")
OUT      <- file.path("results", VERSION, "07_mimicry_robustz")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# --- cohort, from the README sheet of the hit list ---------------------------
N_CASES    <- 41L
N_CONTROLS <- 23L

# --- candidate selection -----------------------------------------------------
# NOTE: no single antigen survives BH correction across the ~2,300 tested
# proteins at this cut-off (smallest Fisher p ~ 0.004, smallest q ~ 0.98), so
# the candidate set is defined by effect size, not by FDR. This is a set-level
# screen: the test below asks about the group of candidates as a whole.
MAX_Q         <- 1      # set to e.g. 0.10 to gate on FDR as well
MIN_DELTA_PCT <- 20
MIN_CASES_HIT <- 6L
MAX_CTRL_PCT  <- 50

# --- background --------------------------------------------------------------
BG_MIN_P     <- 0.5     # one-sided Fisher p: clearly not case-enriched
BG_MAX_DELTA <- 10

# --- k-mer matching ----------------------------------------------------------
K_VALUES        <- 5:8
K_MAIN          <- 6L
MIN_DISTINCT_AA <- 3L

# --- null --------------------------------------------------------------------
NDRAW       <- 2000L    # length-matched background draws
SEED        <- 20261112
set.seed(SEED)

RUN_DECOY_VIRUSES <- FALSE   # secondary, virus-side control (slow; downloads)
NDRAW_VIRAL       <- 50L

msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# =============================================================================
# 1. Candidate and background protein sets
# =============================================================================
msg("1. selecting candidates from ", basename(HIT_XLSX))

per_protein <- as.data.table(read_excel(HIT_XLSX, sheet = "per_protein"))
per_spot    <- as.data.table(read_excel(HIT_XLSX, sheet = "per_spot"))

# gene symbol -> accession. per_protein has no accession column; take it from
# per_spot, preferring a canonical accession, then the most case-enriched spot.
acc_map <- per_spot[!is.na(uniprot) & uniprot != "NA"]
acc_map[, `:=`(delta = pct_cases_hit - pct_controls_hit,
               is_isoform = grepl("-", uniprot, fixed = TRUE))]
setorder(acc_map, gene, is_isoform, -delta)
acc_map <- acc_map[, .(uniprot = uniprot[1]), by = gene]

# HuProt spots that are not human autoantigens (viral/bacterial antigens, tag
# and buffer spots). Excluded from candidates and from the background: a viral
# antigen spot would trivially "resemble" a viral protein.
CONTROL_SPOT <- paste(
  "hep ?[bc]", "ebna", "hsv", "cmv", "ebv", "influenza", "\\bigg\\b", "\\biga\\b",
  "^gst$", "^his[- ]?tag", "biotin", "empty", "buffer", "^blank", "anti-human",
  "lupus la", "\\bantigen control\\b", sep = "|")

prot <- copy(per_protein)
setnames(prot, "protein", "gene")
prot <- merge(prot, acc_map, by = "gene", all.x = TRUE)
prot[, `:=`(
  delta        = pct_cases_hit - pct_controls_hit,
  is_ctrl_spot = grepl(CONTROL_SPOT, gene, ignore.case = TRUE),
  n_cases_miss = N_CASES - n_cases_hit,
  n_ctrl_miss  = N_CONTROLS - n_controls_hit)]

# One-sided Fisher (case-enrichment), BH across the testable proteins only.
testable <- prot[!is_ctrl_spot & !is.na(uniprot), which = TRUE]
prot[, `:=`(p_fisher = NA_real_, q_fdr = NA_real_)]
prot[testable, p_fisher := mapply(function(a, b, c_, d)
  fisher.test(matrix(c(a, b, c_, d), nrow = 2), alternative = "greater")$p.value,
  n_cases_hit, n_cases_miss, n_controls_hit, n_ctrl_miss)]
prot[testable, q_fdr := p.adjust(p_fisher, method = "BH")]
msg("   ", length(testable), " testable proteins; smallest Fisher p = ",
    signif(min(prot$p_fisher, na.rm = TRUE), 3), ", smallest BH q = ",
    signif(min(prot$q_fdr, na.rm = TRUE), 3))

prot[, set := "other"]
prot[!is_ctrl_spot & !is.na(uniprot) & q_fdr <= MAX_Q & delta >= MIN_DELTA_PCT &
       n_cases_hit >= MIN_CASES_HIT & pct_controls_hit <= MAX_CTRL_PCT,
     set := "candidate"]
prot[set == "other" & !is_ctrl_spot & !is.na(uniprot) &
       p_fisher > BG_MIN_P & abs(delta) < BG_MAX_DELTA,
     set := "background"]
msg("   ", sum(prot$set == "candidate"), " candidates, ",
    sum(prot$set == "background"), " background proteins")
stopifnot(sum(prot$set == "candidate") > 0)

# =============================================================================
# 2. Sequences
# =============================================================================
read_fasta <- function(f) {
  s <- Biostrings::readAAStringSet(f)
  h <- names(s)
  data.table(acc = sub("^[a-z]+[|]([^|]+)[|].*$", "\\1", h),
             os  = sub("^.* OS=(.*?) (OX|GN|PE|SV)=.*$", "\\1", h),
             seq = as.character(s))
}

human <- unique(rbind(read_fasta(file.path(REF_DIR, "human_reviewed_isoforms.fasta")),
                      read_fasta(file.path(REF_DIR, "human_array_extra.fasta"))),
                by = "acc")

# exact accession, else the canonical sequence of a retired isoform accession
pset <- prot[set %in% c("candidate", "background")]
pset[, seq_acc := fifelse(uniprot %in% human$acc, uniprot,
                  fifelse(sub("-[0-9]+$", "", uniprot) %in% human$acc,
                          sub("-[0-9]+$", "", uniprot), NA_character_))]
missing_seq <- pset[set == "candidate" & is.na(seq_acc), gene]
if (length(missing_seq)) msg("   no sequence for candidate(s): ",
                             paste(missing_seq, collapse = ", "))
pset <- pset[!is.na(seq_acc)]
pset[, sequence := human$seq[match(seq_acc, human$acc)]]
pset[, length := nchar(sequence)]
msg("   with a sequence: ", sum(pset$set == "candidate"), " candidates, ",
    sum(pset$set == "background"), " background")

# De-duplicate the viral set by sequence: identical proteins from many strains
# of the same virus would otherwise inflate the k-mer pool and the per-virus
# counts.
vir <- read_fasta(file.path(REF_DIR, "viral_human_host_reviewed.fasta"))
n0 <- nrow(vir); vir <- unique(vir, by = "seq")
msg("   viral set: ", nrow(vir), " distinct sequences (", n0, " entries, ",
    uniqueN(vir$os), " virus names)")

# =============================================================================
# 3. k-mer matching
# =============================================================================
kmers_of <- function(s, k) {
  L <- nchar(s); if (L < k) return(character(0))
  substring(s, seq_len(L - k + 1), k:L)
}
keep_kmer <- function(km) {
  ok <- !grepl("[^ACDEFGHIKLMNPQRSTVWY]", km)
  ok[ok] <- vapply(strsplit(km[ok], "", fixed = TRUE),
                   function(x) length(unique(x)) >= MIN_DISTINCT_AA, TRUE)
  ok
}
# Pool of distinct viral k-mers. The low-complexity / non-standard filter is
# applied to the human k-mers only; applying it to the pool as well would not
# change any intersection, and the pool is far bigger.
viral_pool <- function(v, k) unique(unlist(lapply(v$seq, kmers_of, k = k), use.names = FALSE))

per_prot <- list()
prot_km_main <- NULL
for (k in K_VALUES) {
  t0 <- Sys.time()
  pool <- viral_pool(vir, k)
  km_list <- lapply(pset$sequence, function(s) { km <- unique(kmers_of(s, k)); km[keep_kmer(km)] })
  per_prot[[as.character(k)]] <- data.table(
    k = k, gene = pset$gene, uniprot = pset$uniprot, set = pset$set,
    length = pset$length, delta = pset$delta,
    n_kmers  = lengths(km_list),
    n_shared = vapply(km_list, function(km) sum(km %chin% pool), 1L))
  if (k == K_MAIN) prot_km_main <- km_list
  msg("   k = ", k, ": ", format(length(pool), big.mark = ","), " distinct viral k-mers (",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s)")
}
per_prot <- rbindlist(per_prot)
per_prot[, density := 100 * n_shared / pmax(n_kmers, 1)]
fwrite(per_prot, file.path(OUT, "02_kmer_per_protein.csv"))

# =============================================================================
# 4. Candidates vs length-matched background proteins
# =============================================================================
msg("4. ", NDRAW, " length-matched background draws")

bg_len  <- per_prot[k == K_MAIN & set == "background", length]
breaks  <- unique(stats::quantile(bg_len, seq(0, 1, 0.1)))
len_bin <- function(L) findInterval(L, breaks, rightmost.closed = TRUE, all.inside = TRUE)

stats_rows <- list()
for (kv in K_VALUES) {
  r  <- per_prot[k == kv]
  bg <- r[set == "background"]
  cand <- r[set == "candidate"]
  bg_idx <- split(seq_len(nrow(bg)), as.character(len_bin(bg$length)))
  bins <- as.character(len_bin(cand$length))
  bins[!bins %in% names(bg_idx)] <- names(bg_idx)[1]   # safety for empty bins

  obs_density <- mean(cand$density)
  obs_any     <- mean(cand$n_shared > 0)
  draws <- replicate(NDRAW, {
    i <- vapply(bins, function(b) { v <- bg_idx[[b]]; v[sample.int(length(v), 1)] }, 1L)
    c(mean(bg$density[i]), mean(bg$n_shared[i] > 0))
  })
  stats_rows[[length(stats_rows) + 1]] <- data.table(
    k = kv, n_candidates = nrow(cand), n_background = nrow(bg), n_draws = NDRAW,
    obs_density = obs_density, null_density = mean(draws[1, ]),
    null_density_q95 = quantile(draws[1, ], 0.95),
    ratio_density = obs_density / mean(draws[1, ]),
    p_density = (sum(draws[1, ] >= obs_density) + 1) / (NDRAW + 1),
    obs_frac_any = obs_any, null_frac_any = mean(draws[2, ]),
    p_frac_any = (sum(draws[2, ] >= obs_any) + 1) / (NDRAW + 1))
}
overall <- rbindlist(stats_rows)
fwrite(overall, file.path(OUT, "03_candidates_vs_background.csv"))
print(overall[, .(k, n_candidates, obs_density = round(obs_density, 3),
                  null_density = round(null_density, 3), ratio = round(ratio_density, 2),
                  p_density = round(p_density, 4),
                  obs_frac_any = round(obs_frac_any, 2), p_frac_any = round(p_frac_any, 4))])

# Per-candidate detail at K_MAIN, with its own length-matched background mean
cand_main <- per_prot[k == K_MAIN & set == "candidate"]
bg_main   <- per_prot[k == K_MAIN & set == "background"]
bg_main[, bin := len_bin(length)]
cand_main[, bin := len_bin(length)]
bg_bin_mean <- bg_main[, .(bg_density = mean(density), n_bg = .N), by = bin]
cand_main <- merge(cand_main, bg_bin_mean, by = "bin", all.x = TRUE)
cand_main[, ratio := density / pmax(bg_density, 1e-9)]
setorder(cand_main, -ratio)
fwrite(cand_main[, .(gene, uniprot, length, delta, n_kmers, n_shared,
                     density, bg_density, n_bg, ratio)],
       file.path(OUT, "04_per_candidate.csv"))
print(head(cand_main[, .(gene, length, delta, n_shared, density = round(density, 2),
                         bg_density = round(bg_density, 2), ratio = round(ratio, 2))], 20))

# =============================================================================
# 5. Which human viruses contribute the shared peptides, and which peptides
# =============================================================================
vk <- vir[, .(kmer = kmers_of(seq, K_MAIN)), by = .(acc, os)]
cand_rows <- which(pset$set == "candidate")
map_tbl <- rbindlist(lapply(cand_rows, function(i)
  data.table(gene = pset$gene[i], uniprot = pset$uniprot[i], kmer = prot_km_main[[i]])))
hits <- vk[kmer %chin% unique(map_tbl$kmer)]

per_virus <- hits[, .(n_shared_kmers = uniqueN(kmer), n_viral_proteins = uniqueN(acc)),
                  by = os][order(-n_shared_kmers)]
fwrite(per_virus, file.path(OUT, "05_per_virus.csv"))
print(head(per_virus, 15))

peptides <- merge(map_tbl, hits, by = "kmer", allow.cartesian = TRUE)
peptides <- peptides[, .(n_viral_proteins = uniqueN(acc), n_viruses = uniqueN(os),
                         viruses = paste(sort(unique(os))[1:min(5, uniqueN(os))], collapse = "; ")),
                     by = .(gene, uniprot, kmer)][order(gene, -n_viral_proteins)]
fwrite(peptides, file.path(OUT, "06_shared_peptides.csv"))
msg("   ", nrow(peptides), " candidate x shared peptide rows")

# =============================================================================
# 6. Optional second control: viruses that do not infect primates
# =============================================================================
if (RUN_DECOY_VIRUSES) {
  DECOY_VIRAL <- file.path(REF_DIR, "viral_nonprimate_host_reviewed.fasta")
  DECOY_QUERY <- "(taxonomy_id:10239) AND (reviewed:true) NOT (virus_host_id:9443)"
  if (!file.exists(DECOY_VIRAL)) {
    msg("   fetching decoy viral set (public query, nothing study-derived sent)")
    r <- httr::GET("https://rest.uniprot.org/uniprotkb/stream",
                   query = list(query = DECOY_QUERY, format = "fasta"),
                   httr::write_disk(DECOY_VIRAL, overwrite = TRUE), httr::timeout(1800))
    httr::stop_for_status(r)
    cat(sprintf("%s\t%s\t%d\t%s\t%s\n", basename(DECOY_VIRAL), DECOY_QUERY,
                sum(startsWith(readLines(DECOY_VIRAL, warn = FALSE), ">")),
                httr::headers(r)[["x-uniprot-release"]], format(Sys.time())),
        file = file.path(REF_DIR, "download_log.txt"), append = TRUE)
  }
  dec <- unique(read_fasta(DECOY_VIRAL), by = "seq")
  target <- sum(nchar(vir$seq)); dlen <- nchar(dec$seq)
  cand_km <- prot_km_main[cand_rows]; cand_n <- lengths(cand_km)
  null_mean <- replicate(NDRAW_VIRAL, {
    i <- sample.int(nrow(dec))
    pool <- viral_pool(dec[i[cumsum(dlen[i]) <= target]], K_MAIN)
    mean(100 * vapply(cand_km, function(km) sum(km %chin% pool), 1L) / pmax(cand_n, 1))
  })
  obs <- mean(cand_main$density)
  fwrite(data.table(k = K_MAIN, n_draws = NDRAW_VIRAL,
                    obs_density_human_viruses = obs,
                    mean_density_decoy_viruses = mean(null_mean),
                    ratio = obs / mean(null_mean),
                    p = (sum(null_mean >= obs) + 1) / (NDRAW_VIRAL + 1)),
         file.path(OUT, "07_vs_decoy_viruses.csv"))
}

msg("Done. Outputs in ", normalizePath(OUT))
