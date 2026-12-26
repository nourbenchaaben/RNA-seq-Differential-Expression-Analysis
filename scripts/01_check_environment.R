#!/usr/bin/env Rscript
# =============================================================================
# 01_check_environment.R
# -----------------------------------------------------------------------------
# PURPOSE
#   Prove that the environment is complete and record it for reproducibility.
#   Produces docs/session_info_phase1.txt, which is committed to Git so that
#   every result in this repository can be traced to exact software versions.
#
# HOW TO RUN
#   source("scripts/01_check_environment.R")
#   or: Rscript scripts/01_check_environment.R
#
# EXPECTED OUTPUT
#   1. A printed table: package | installed | version  (all TRUE)
#   2. "All packages present: TRUE"
#   3. The file docs/session_info_phase1.txt
# =============================================================================

required <- c(
  # CRAN
  "dplyr", "ggplot2", "readr", "tibble", "tidyr", "stringr", "purrr",
  "pheatmap", "RColorBrewer", "ggrepel", "patchwork", "scales",
  "matrixStats", "sessioninfo", "renv", "rmarkdown", "knitr", "kableExtra",
  # Bioconductor
  "DESeq2", "apeglm", "SummarizedExperiment", "GEOquery",
  "AnnotationDbi", "org.Hs.eg.db", "clusterProfiler", "enrichplot",
  "DOSE", "GO.db", "EnhancedVolcano"
)

ok <- vapply(required, requireNamespace, logical(1), quietly = TRUE)

report <- data.frame(
  package   = required,
  installed = unname(ok),
  version   = vapply(
    required,
    function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_,
    character(1)
  ),
  stringsAsFactors = FALSE
)

print(report, row.names = FALSE)
message("\nAll packages present: ", all(ok))

## ---- Record the session ----------------------------------------------------
if (!dir.exists("docs")) dir.create("docs")

out_file <- file.path("docs", "session_info_phase1.txt")
writeLines(
  c(
    "RNA-seq Differential Expression Analysis - Phase 1 environment record",
    paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("R version:", R.version.string),
    paste("Platform :", R.version$platform),
    "",
    "---- Requested packages ----",
    capture.output(print(report, row.names = FALSE)),
    "",
    "---- Full session information ----",
    capture.output(sessioninfo::session_info())
  ),
  con = out_file
)
message("Wrote ", out_file, " - commit this file to Git.")

if (!all(ok)) {
  warning("Some packages are missing: run scripts/00_install_packages.R first.",
          call. = FALSE)
}
