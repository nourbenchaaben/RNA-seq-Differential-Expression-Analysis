#!/usr/bin/env Rscript
# =============================================================================
# scripts/02_download_data.R          PHASE 2 - DATA COLLECTION
# -----------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
#   1. Downloads two files from NCBI GEO (only if not already present):
#        - the RAW COUNT matrix      (GSE171110_Data_RNAseq_raw_counts_geo.txt.gz)
#        - the series matrix         (sample metadata)
#      The deposited *normalised* matrix is deliberately NOT downloaded: DESeq2
#      needs raw counts, and pre-normalised input invalidates its model.
#   2. Parses the count file explicitly, because it has THREE annotation rows
#      before the genes (a naive read.csv would turn them into "genes").
#   3. Builds a tidy sample-metadata table (one row per sample).
#   4. Runs consistency checks and writes a small data summary table.
#
# INPUT   internet access (once), or pre-downloaded files in data/raw/
# OUTPUT  data/processed/counts_raw.rds          matrix genes x samples
#         data/processed/counts_raw.csv          same, human-readable
#         data/processed/sample_metadata.csv     one row per sample
#         results/tables/phase2_data_summary.csv
#
# RUN     source("scripts/02_download_data.R")
# =============================================================================

source("R/utils.R")
suppressPackageStartupMessages({
  library(dplyr)
})

raw_dir  <- "data/raw"
proc_dir <- "data/processed"
tab_dir  <- "results/tables"
for (d in c(raw_dir, proc_dir, tab_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

counts_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171110/",
                     "suppl/GSE171110_Data_RNAseq_raw_counts_geo.txt.gz")
matrix_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171110/",
                     "matrix/GSE171110_series_matrix.txt.gz")
counts_gz  <- file.path(raw_dir, "GSE171110_Data_RNAseq_raw_counts_geo.txt.gz")
matrix_gz  <- file.path(raw_dir, "GSE171110_series_matrix.txt.gz")

# ---------------------------------------------------------------------------
# 1. Download (idempotent: re-running never re-downloads)
# ---------------------------------------------------------------------------
download_if_needed <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 10^5) {
    message("already downloaded: ", dest)
    return(invisible(dest))
  }
  message("downloading: ", url)
  utils::download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
  if (!file.exists(dest) || file.size(dest) < 10^5) {
    stop("Download failed or file is too small: ", dest, "\n",
         "  Check your internet connection, then try the URL manually in a browser.",
         call. = FALSE)
  }
  message("  saved ", round(file.size(dest) / 1024^2, 1), " MB -> ", dest)
  invisible(dest)
}

download_if_needed(counts_url, counts_gz)
download_if_needed(matrix_url, matrix_gz)

# ---------------------------------------------------------------------------
# 2. Parse the count matrix
# ---------------------------------------------------------------------------
# The verified layout of the file is:
#   row 1 : "Sample_sheet" + 54 sample labels      (e.g. 507-V, 1-C, 56)
#   row 2 : "Sample_ID"    + submitter sample IDs
#   row 3 : "Code_Patient" + de-identified patient codes
#   row 4+: gene symbol in column 1, then one numeric column per sample
#
# Two practical hazards handled below:
#   (a) the file is TAB separated, but some browsers/editors render tabs as
#       spaces, so we detect the separator instead of assuming it;
#   (b) columns are read as text first, so nothing is silently coerced.
read_geo_counts <- function(gz_path) {
  first_line <- readLines(gzfile(gz_path, "rt"), n = 1, warn = FALSE)
  sep <- if (grepl("\t", first_line, fixed = TRUE)) "\t" else ""

  if (!nzchar(sep)) {
    warning("No tab character found in the header line; assuming whitespace.\n",
            "  If parsing fails, run: readLines(gzfile('", gz_path, "'), n = 3)",
            call. = FALSE)
  }

  dat <- utils::read.delim(
    gz_path,
    header           = FALSE,
    sep              = sep,
    quote            = "",
    comment.char     = "",
    check.names      = FALSE,
    stringsAsFactors = FALSE,
    colClasses       = "character",
    fill             = !nzchar(sep)
  )

  if (nrow(dat) < 10000) {
    stop("Only ", nrow(dat), " lines parsed - the file layout is not what we ",
         "expect. Inspect the first 3 lines with readLines().", call. = FALSE)
  }

  sample_labels <- unlist(dat[1, -1], use.names = FALSE)
  sample_ids    <- unlist(dat[2, -1], use.names = FALSE)
  patient_codes <- unlist(dat[3, -1], use.names = FALSE)

  body <- dat[-(1:3), , drop = FALSE]
  genes <- trimws(body[[1]])

  counts <- apply(body[, -1, drop = FALSE], 2, function(x) {
    x <- trimws(x)
    x[x == ""] <- "0"
    suppressWarnings(as.numeric(x))
  })
  counts <- matrix(counts, nrow = length(genes))
  rownames(counts) <- genes
  colnames(counts) <- sample_labels

  n_bad <- sum(is.na(counts))
  if (n_bad > 0) {
    stop(n_bad, " non-numeric or missing cells found in the count matrix. ",
         "Inspect the offending rows before continuing.", call. = FALSE)
  }

  annotation <- data.frame(
    sample_id      = sample_labels,
    submitter_id   = sample_ids,
    code_patient   = patient_codes,
    stringsAsFactors = FALSE
  )

  list(counts = counts, annotation = annotation)
}

message("\nParsing count matrix ...")
parsed <- read_geo_counts(counts_gz)
counts <- parsed$counts
message("  parsed: ", fmt_int(nrow(counts)), " genes x ", ncol(counts), " samples")

# ---------------------------------------------------------------------------
# 3. Parse the series matrix (sample metadata)
# ---------------------------------------------------------------------------
# The series matrix is a SOFT-formatted text file. Every sample-level field is
# one line of tab-separated, double-quoted values, e.g.
#   !Sample_title  "507-V Healthy"  "1-C Severe Covid-19" ...
# Characteristics look like:  !Sample_characteristics_ch1  "status: Healthy" ...
parse_series_matrix <- function(gz_path) {
  lines <- readLines(gzfile(gz_path, "rt"), warn = FALSE)

  field <- function(key) {
    idx <- grep(paste0("^", key, "(\t| )"), lines)
    if (length(idx) == 0) return(NULL)
    vals <- regmatches(lines[idx[1]], gregexpr('"[^"]*"', lines[idx[1]]))[[1]]
    gsub('^"|"$', "", vals)
  }

  gsm     <- field("!Sample_geo_accession")
  title   <- field("!Sample_title")
  charset <- field("!Sample_characteristics_ch1")

  if (is.null(gsm) || is.null(title) || is.null(charset)) {
    stop("Could not parse the series matrix: a required field is missing.",
         call. = FALSE)
  }
  n <- length(gsm)
  if (length(title) != n || length(charset) != n) {
    stop("Inconsistent number of values in the series matrix.", call. = FALSE)
  }

  data.frame(gsm = gsm, title = title, characteristics = charset,
             stringsAsFactors = FALSE)
}

message("Parsing series matrix ...")
series <- parse_series_matrix(matrix_gz)

# ---------------------------------------------------------------------------
# 4. Build the tidy metadata table
# ---------------------------------------------------------------------------
meta <- series
meta$sample_id <- stringr::word(meta$title, 1)      # first token = count column
meta$status_raw <- sub("^[^:]*:\\s*", "", meta$characteristics)

meta$group <- dplyr::case_when(
  grepl("healthy",  meta$status_raw, ignore.case = TRUE) ~ "healthy",
  grepl("severe",   meta$status_raw, ignore.case = TRUE) ~ "severe_covid",
  TRUE ~ NA_character_
)
if (any(is.na(meta$group))) {
  stop("Unrecognised group labels in the series matrix: ",
       paste(unique(meta$status_raw[is.na(meta$group)]), collapse = ", "),
       call. = FALSE)
}

# Candidate technical covariate, NOT a validated batch variable.
# GEO provides no batch field; the titles merely carry a suffix (-V / -C / none).
# We keep it as a diagnostic variable and test it in QC. We do not model it
# blindly: see the confounding check in scripts/03_qc_filtering.R.
meta$suffix <- ifelse(grepl("-V$", meta$sample_id), "V",
                      ifelse(grepl("-C$", meta$sample_id), "C", "none"))

meta <- merge(meta, parsed$annotation, by = "sample_id", all.x = TRUE, sort = FALSE)
meta <- meta[match(colnames(counts), meta$sample_id), , drop = FALSE]

meta <- meta[, c("sample_id", "gsm", "title", "group", "suffix",
                 "status_raw", "submitter_id", "code_patient")]
rownames(meta) <- meta$sample_id

# ---------------------------------------------------------------------------
# 5. Consistency checks - the part that protects the whole analysis
# ---------------------------------------------------------------------------
if (any(is.na(meta$gsm))) {
  stop("Some count-matrix columns could not be matched to GEO samples.",
       call. = FALSE)
}
if (!identical(colnames(counts), meta$sample_id)) {
  stop("Count matrix columns and metadata rows are not in the same order.",
       call. = FALSE)
}
if (any(duplicated(rownames(counts)))) {
  stop(sum(duplicated(rownames(counts))), " duplicated gene symbols remain.",
       call. = FALSE)
}

# Non-integer values are EXPECTED here: the submitter deposited estimated
# counts from an EM-based quantifier. DESeq2 accepts expected counts (this is
# the same kind of input tximport provides). We document it instead of rounding.
frac_share <- mean(abs(counts - round(counts)) > 1e-6)

# Globin-depletion sanity check: haemoglobin transcripts should NOT dominate.
cpm <- calc_cpm(counts)
top_genes <- names(sort(rowMeans(cpm), decreasing = TRUE))[1:10]

# ---------------------------------------------------------------------------
# 6. Save
# ---------------------------------------------------------------------------
saveRDS(counts, file.path(proc_dir, "counts_raw.rds"))
utils::write.csv(data.frame(gene = rownames(counts), counts, check.names = FALSE),
                 file.path(proc_dir, "counts_raw.csv"), row.names = FALSE)
utils::write.csv(meta, file.path(proc_dir, "sample_metadata.csv"), row.names = FALSE)

summary_tbl <- data.frame(
  item = c("dataset accession",
           "n_genes_in_file",
           "n_samples",
           "n_healthy",
           "n_severe_covid",
           "n_genes_all_zero",
           "share_cells_non_integer",
           "library_size_min",
           "library_size_median",
           "library_size_max",
           "top_expressed_gene",
           "top_gene_mean_cpm"),
  value = c("GSE171110",
            fmt_int(nrow(counts)),
            format(ncol(counts)),
            format(sum(meta$group == "healthy")),
            format(sum(meta$group == "severe_covid")),
            fmt_int(sum(rowSums(counts) == 0)),
            formatC(frac_share, format = "f", digits = 3),
            fmt_int(min(colSums(counts))),
            fmt_int(stats::median(colSums(counts))),
            fmt_int(max(colSums(counts))),
            top_genes[1],
            formatC(mean(cpm[top_genes[1], ]), format = "f", digits = 1)),
  stringsAsFactors = FALSE
)
utils::write.csv(summary_tbl, file.path(tab_dir, "phase2_data_summary.csv"),
                 row.names = FALSE)

# ---------------------------------------------------------------------------
# 7. Report to the console
# ---------------------------------------------------------------------------
message("\n== Phase 2 summary ==")
for (i in seq_len(nrow(summary_tbl))) {
  message("  ", format(summary_tbl$item[i], width = 26), summary_tbl$value[i])
}

message("\nGroup sizes:")
print(table(meta$group))
message("Candidate technical covariate (suffix) x group:")
print(table(meta$suffix, meta$group))

message("\nTop expressed genes by mean CPM: ", paste(top_genes, collapse = ", "))
if (any(c("HBB", "HBA1", "HBA2", "ALAS2") %in% top_genes)) {
  message("  NOTE: globin transcripts are still abundant - globin depletion may ",
          "have been partial. This affects sensitivity, not validity.")
} else {
  message("  OK: globin transcripts do not dominate (globin depletion worked).")
}

message("\nWrote:")
message("  data/processed/counts_raw.rds")
message("  data/processed/counts_raw.csv")
message("  data/processed/sample_metadata.csv")
message("  results/tables/phase2_data_summary.csv")
message("\nNext: source(\"scripts/03_qc_filtering.R\")")
