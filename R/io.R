#!/usr/bin/env Rscript
# =============================================================================
# R/io.R
# -----------------------------------------------------------------------------
# File readers for GEO data, kept separate from the pipeline so that they can be
# unit-tested WITHOUT downloading anything (see tests/test_io.R).
#
# Two readers:
#   read_geo_counts()      - GSE171110 raw-count matrix (3 annotation rows)
#   parse_series_matrix()  - GEO series matrix (sample metadata)
# =============================================================================

#' Read the GSE171110 raw count matrix
#'
#' The deposited file has THREE annotation rows before the genes:
#'   row 1: "Sample_sheet" + sample labels    (e.g. 507-V, 1-C, 56)
#'   row 2: "Sample_ID"    + submitter IDs
#'   row 3: "Code_Patient" + de-identified patient codes
#'   row 4+: gene symbol in column 1, then one numeric column per sample
#'
#' A naive read.csv(..., row.names = 1) would silently turn rows 1-3 into
#' "genes", which is why this parser is explicit.
#'
#' @param path        path to the .txt.gz file
#' @param min_rows    guard against a layout mismatch (set to 0 in unit tests)
#' @return list(counts = numeric matrix, annotation = data.frame)
read_geo_counts <- function(path, min_rows = 1000) {
  # Hazard (a): the file is TAB separated, but some editors/browsers render tabs
  # as spaces, so we detect the separator instead of assuming it.
  first_line <- readLines(gzfile(path, "rt"), n = 1, warn = FALSE)
  sep <- if (grepl("\t", first_line, fixed = TRUE)) "\t" else ""

  if (!nzchar(sep)) {
    warning("No tab character found in the header line; assuming whitespace.\n",
            "  If parsing fails, inspect with: readLines(gzfile('", path, "'), n = 3)",
            call. = FALSE)
  }

  # Hazard (b): everything is read as text first, so nothing is silently coerced.
  dat <- utils::read.delim(
    path,
    header           = FALSE,
    sep              = sep,
    quote            = "",
    comment.char     = "",
    check.names      = FALSE,
    stringsAsFactors = FALSE,
    colClasses       = "character",
    fill             = !nzchar(sep)
  )

  if (nrow(dat) < min_rows) {
    stop("Only ", nrow(dat), " lines parsed - the file layout is not what we ",
         "expect. Inspect the first 3 lines with readLines().", call. = FALSE)
  }

  sample_labels <- unlist(dat[1, -1], use.names = FALSE)
  sample_ids    <- unlist(dat[2, -1], use.names = FALSE)
  patient_codes <- unlist(dat[3, -1], use.names = FALSE)

  body  <- dat[-(1:3), , drop = FALSE]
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
    sample_id        = sample_labels,
    submitter_id     = sample_ids,
    code_patient     = patient_codes,
    stringsAsFactors = FALSE
  )

  list(counts = counts, annotation = annotation)
}

#' Parse a GEO series matrix (sample-level metadata only)
#'
#' The series matrix is SOFT-formatted: each sample-level field is one line of
#' tab-separated, double-quoted values, e.g.
#'   !Sample_title  "507-V Healthy"  "1-C Severe Covid-19"
#'   !Sample_characteristics_ch1  "status: Healthy"  "status: Severe Covid-19"
#'
#' @param path path to GSE*_series_matrix.txt.gz (or plain text)
#' @return data.frame(gsm, title, characteristics)
parse_series_matrix <- function(path) {
  lines <- readLines(gzfile(path, "rt"), warn = FALSE)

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
