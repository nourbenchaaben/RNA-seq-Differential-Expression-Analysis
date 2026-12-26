#!/usr/bin/env Rscript
# =============================================================================
# tests/test_io.R - unit tests for the GEO readers and the filtering rule
# -----------------------------------------------------------------------------
# These tests never touch the internet. They write SYNTHETIC files that copy the
# real GSE171110 layout exactly (3 annotation rows, tab-separated, non-integer
# estimated counts, sample labels like "1-C"), then check that our parsers
# recover what was written.
#
# This is the part of the pipeline most likely to break on a new dataset, and
# the part a reviewer is least able to verify by eye - so it is the part we test.
#
# RUN   source("tests/run_tests.R")     or     Rscript tests/test_io.R
# =============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Packages missing. Run: source(\"scripts/00_install_packages.R\")",
       call. = FALSE)
}
source("R/utils.R")
source("R/io.R")
source("tests/helpers.R")

## ---- fixtures --------------------------------------------------------------
# Copy the deposited file layout: row 1 Sample_sheet, row 2 Sample_ID,
# row 3 Code_Patient, then gene symbol + numeric columns.
make_fixture_counts <- function(path, counts, labels) {
  hdr1 <- c("Sample_sheet", labels)
  hdr2 <- c("Sample_ID", paste0("ID_", seq_along(labels)))
  hdr3 <- c("Code_Patient", paste0("P-", seq_along(labels)))

  # Estimated counts, i.e. deliberately non-integer, like the real file.
  body <- data.frame(gene = rownames(counts), counts, check.names = FALSE)

  writeLines(paste(hdr1, collapse = "\t"), path)
  utils::write.table(body, path, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = FALSE, append = TRUE)
  invisible(path)
}

make_fixture_series <- function(path, titles, statuses) {
  gsm <- paste0("GSM", 1000 + seq_along(titles))
  q <- function(v) paste0('"', v, '"')
  writeLines(c(
    '!Series_title\t"synthetic fixture"',
    paste0("!Series_geo_accession\t", paste(q(gsm), collapse = "\t")),
    paste0("!Sample_geo_accession\t", paste(q(gsm), collapse = "\t")),
    paste0("!Sample_title\t", paste(q(titles), collapse = "\t")),
    paste0("!Sample_characteristics_ch1\t", paste(q(statuses), collapse = "\t"))
  ), path)
  invisible(path)
}

## ---- checks ----------------------------------------------------------------
run_checks <- function() {
  res <- list()

  tmp <- tempfile(fileext = ".txt")
  labels <- c("507-V", "1189-V", "1-C", "56")      # real-world label shapes
  set.seed(1)
  counts_in <- matrix(
    rnbinom(24, mu = 300, size = 5) + 0.1234,      # non-integer values
    nrow = 6,
    dimnames = list(sprintf("GENE%d", 1:6), labels)
  )
  make_fixture_counts(tmp, counts_in, labels)

  parsed <- read_geo_counts(tmp, min_rows = 0)
  counts_out <- parsed$counts

  res[[length(res) + 1]] <- check_equal(dim(counts_out), c(6L, 4L),
                                        "counts: dimensions are genes x samples")
  res[[length(res) + 1]] <- check_equal(colnames(counts_out), labels,
                                        "counts: sample labels preserved (dashes intact)")
  res[[length(res) + 1]] <- check_equal(rownames(counts_out), rownames(counts_in),
                                        "counts: gene symbols preserved")
  res[[length(res) + 1]] <- check(
    isTRUE(all.equal(unname(counts_out), unname(counts_in), tolerance = 1e-6)),
    "counts: values round-trip exactly (annotation rows not parsed as genes)")
  res[[length(res) + 1]] <- check(
    is.numeric(counts_out) && !anyNA(counts_out),
    "counts: numeric, no NA introduced")
  res[[length(res) + 1]] <- check_equal(nrow(parsed$annotation), 4L,
                                        "counts: annotation table has one row per sample")
  res[[length(res) + 1]] <- check_equal(parsed$annotation$code_patient,
                                        paste0("P-", 1:4),
                                        "counts: Code_Patient row captured separately")

  ## series matrix -----------------------------------------------------------
  tmp2 <- tempfile(fileext = ".txt")
  titles   <- c("507-V Healthy", "1189-V Healthy",
                "1-C Severe Covid-19", "56 Severe Covid-19")
  statuses <- c("status: Healthy", "status: Healthy",
                "status: Severe Covid-19", "status: Severe Covid-19")
  make_fixture_series(tmp2, titles, statuses)

  series <- parse_series_matrix(tmp2)
  res[[length(res) + 1]] <- check_equal(nrow(series), 4L,
                                        "series matrix: one row per sample")
  res[[length(res) + 1]] <- check_equal(series$title, titles,
                                        "series matrix: titles parsed")
  res[[length(res) + 1]] <- check(
    all(grepl("^status: ", series$characteristics)),
    "series matrix: characteristics parsed with their key")

  # The group rule used in scripts/02_download_data.R
  groups <- ifelse(grepl("healthy", sub("^[^:]*:\\s*", "", series$characteristics),
                         ignore.case = TRUE), "healthy", "severe_covid")
  res[[length(res) + 1]] <- check_equal(groups,
                                        c("healthy", "healthy", "severe_covid", "severe_covid"),
                                        "series matrix: group assignment correct")

  ## filtering rule ----------------------------------------------------------
  test_counts <- matrix(c(
    0,   0,   0,   0,      # all zero -> removed
    100, 120, 90,  110,    # high in all   -> kept
    50,  0,   0,   0,      # 1 sample only -> removed (min_samples = 4)
    20,  30,  25,  40      # in all        -> kept
  ), nrow = 4, byrow = TRUE,
  dimnames = list(paste0("g", 1:4), paste0("s", 1:4)))

  kept <- filter_low_counts(test_counts, min_count = 10, min_samples = 4)
  res[[length(res) + 1]] <- check_equal(rownames(test_counts)[kept],
                                        c("g2", "g4"),
                                        "filter: keeps genes detected in enough samples")

  ## figure saving -----------------------------------------------------------
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    dir <- file.path(tempdir(), "figtest")
    p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3),
                         ggplot2::aes(x, y)) + ggplot2::geom_point()
    suppressMessages(save_figure(p, "test_fig", width = 3, height = 2, dir = dir))
    res[[length(res) + 1]] <- check(
      file.exists(file.path(dir, "test_fig.png")) &&
        file.exists(file.path(dir, "test_fig.pdf")),
      "figures: save_figure() writes both PNG and PDF")
  } else {
    res[[length(res) + 1]] <- check(TRUE, "figures: skipped (ggplot2 not installed)")
  }

  do.call(rbind, res)
}

if (sys.nframe() == 0) report(run_checks())
