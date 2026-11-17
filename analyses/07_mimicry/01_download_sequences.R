# =============================================================================
# 07 MIMICRY, step 1  --  download reference sequences from UniProt
# =============================================================================
# Public reference data only. Nothing derived from the study is sent: the
# human set is the whole reviewed proteome (plus any array accessions it
# lacks, i.e. the full array list, not the hit list).
#
#   human_reviewed_isoforms.fasta  reviewed human proteins incl. isoforms
#   human_array_extra.fasta        array accessions not in the file above
#   viral_human_host_reviewed.fasta reviewed proteins of viruses with host
#                                  Homo sapiens (taxonomy 10239, host 9606)
#   download_log.txt               UniProt release and date of each download
#
# Written to data/reference/ (git-ignored). Re-run to refresh.
# Run from the project root:  Rscript analyses/07_mimicry/01_download_sequences.R
# =============================================================================

RAW_FILE <- "raw_log2_mfi.csv"   # for the array accession list
REF_DIR  <- file.path("data", "reference")
dir.create(REF_DIR, recursive = TRUE, showWarnings = FALSE)

STREAM <- "https://rest.uniprot.org/uniprotkb/stream"
UNIPROT_ACC <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$"

download_query <- function(query, file, isoforms = FALSE) {
  r <- httr::GET(STREAM, query = list(query = query, format = "fasta",
                                      includeIsoform = tolower(as.character(isoforms))),
                 httr::write_disk(file, overwrite = TRUE), httr::timeout(1800))
  httr::stop_for_status(r)
  n <- sum(startsWith(readLines(file, warn = FALSE), ">"))
  rel <- httr::headers(r)[["x-uniprot-release"]]
  cat(sprintf("%-34s %6d sequences  (UniProt release %s)\n", basename(file), n, rel))
  cat(sprintf("%s\t%s\t%d\t%s\t%s\n", basename(file), query, n, rel, format(Sys.time())),
      file = file.path(REF_DIR, "download_log.txt"), append = TRUE)
  invisible(file)
}

human_file <- file.path(REF_DIR, "human_reviewed_isoforms.fasta")
download_query("(organism_id:9606) AND (reviewed:true)", human_file, isoforms = TRUE)

viral_file <- file.path(REF_DIR, "viral_human_host_reviewed.fasta")
download_query("(taxonomy_id:10239) AND (virus_host_id:9606) AND (reviewed:true)", viral_file)

# --- array accessions missing from the reviewed human set ---------------------
raw <- utils::read.csv(RAW_FILE, stringsAsFactors = FALSE)
acc <- unique(vapply(strsplit(raw$Name, "|", fixed = TRUE),
                     function(x) if (length(x) > 1) trimws(x[2]) else NA_character_, character(1)))
acc <- acc[!is.na(acc) & grepl(UNIPROT_ACC, acc)]
have <- sub("^>[a-z]+[|]([^|]+)[|].*$", "\\1",
            grep("^>", readLines(human_file, warn = FALSE), value = TRUE))
missing <- setdiff(acc, have)
cat(sprintf("Array accessions: %d | in reviewed human set: %d | to fetch: %d\n",
            length(acc), length(acc) - length(missing), length(missing)))

extra_file <- file.path(REF_DIR, "human_array_extra.fasta")
unlink(extra_file)
fetch_acc <- function(ids) {
  r <- httr::GET("https://rest.uniprot.org/uniprotkb/accessions",
                 query = list(accessions = paste(ids, collapse = ","), format = "fasta"),
                 httr::timeout(600))
  if (httr::status_code(r) != 200) return(NULL)
  httr::content(r, as = "text", encoding = "UTF-8")
}
if (length(missing)) {
  # batches of 100; a batch that fails (e.g. a retired accession) is retried one by one
  for (b in split(missing, ceiling(seq_along(missing) / 100))) {
    txt <- fetch_acc(b)
    if (is.null(txt)) txt <- paste(unlist(lapply(b, fetch_acc)), collapse = "")
    cat(txt, file = extra_file, append = TRUE)
  }
  got <- sub("^>[a-z]+[|]([^|]+)[|].*$", "\\1", grep("^>", readLines(extra_file, warn = FALSE), value = TRUE))
  cat(sprintf("Fetched %d of %d missing accessions; still missing: %d\n",
              length(intersect(missing, got)), length(missing), length(setdiff(missing, got))))
  cat(sprintf("%s\taccessions missing from reviewed set\t%d\t-\t%s\n", basename(extra_file),
              length(got), format(Sys.time())), file = file.path(REF_DIR, "download_log.txt"), append = TRUE)
}
