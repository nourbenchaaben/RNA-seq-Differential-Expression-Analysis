#!/usr/bin/env Rscript
# =============================================================================
# 00_install_packages.R
# -----------------------------------------------------------------------------
# PURPOSE
#   Install every R package used in this project, in the correct order
#   (CRAN first, then Bioconductor), and print a verification table.
#
# HOW TO RUN
#   Open the project in RStudio, set the working directory to the project root
#   (Session > Set Working Directory > To Project Directory), then either:
#     source("scripts/00_install_packages.R")     # interactive
#   or from a terminal at the project root:
#     Rscript scripts/00_install_packages.R
#
# EXPECTED OUTPUT
#   Lines telling you what is being installed, then a data.frame with one row
#   per package: package name, TRUE/FALSE (installed), version.
#   The last line must read: "Missing packages: 0 / N".
#
# NOTES
#   * First run can take 20-60 minutes (compilation).
#   * If a package fails to compile on Windows, install Rtools; on macOS,
#     install the Xcode command line tools. See docs in README.
#   * Nothing here depends on your OS. Re-running is safe: installed packages
#     are skipped.
# =============================================================================

message("== RNA-seq DE project :: package installation ==")
message("R version: ", getRversion(), "   Platform: ", R.version$platform)

if (getRversion() < "4.3.0") {
  warning("R >= 4.3 is strongly recommended. Update R before installing if you ",
          "get version conflicts.", call. = FALSE)
}

## ---- 1. Repositories --------------------------------------------------------
# One stable CRAN mirror; Bioconductor versions are chosen automatically for
# the running R version by BiocManager (so we never hard-code a release).
options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
message("Bioconductor release matched to this R: ", as.character(BiocManager::version()))

## ---- 2. What each package is for -------------------------------------------
# CRAN
cran_packages <- c(
  "dplyr",         # data manipulation (filter, mutate, arrange)
  "ggplot2",       # all custom figures
  "readr",         # fast, predictable file reading
  "tibble",        # modern data frames
  "tidyr",         # reshape long/wide
  "stringr",       # string cleaning (sample titles)
  "purrr",         # functional iteration
  "pheatmap",      # sample-correlation and top-gene heatmaps
  "RColorBrewer",  # colour palettes
  "ggrepel",       # label genes without overlap
  "patchwork",     # assemble multi-panel figures
  "scales",        # axis formatting (log10, percent)
  "matrixStats",   # fast per-row statistics (library-size summaries)
  "sessioninfo",   # record exact versions for reproducibility
  "renv",          # lock the environment (renv.lock)
  "rmarkdown",     # the analysis notebook
  "knitr",         # notebook engine
  "svglite",       # vector (SVG) figures for publication
  "kableExtra"     # formatted tables in the R Markdown report
)

# Bioconductor
bioc_packages <- c(
  "DESeq2",               # the differential expression engine
  "apeglm",               # log2 fold-change shrinkage (lfcShrink)
  "SummarizedExperiment", # container used by DESeq2 / GEOquery
  "GEOquery",             # download GEO series matrix (sample metadata)
  "AnnotationDbi",        # annotation interface
  "org.Hs.eg.db",         # human gene annotation (symbol -> Entrez -> GO)
  "clusterProfiler",      # GO / KEGG over-representation analysis
  "enrichplot",           # enrichment dotplots / barplots
  "DOSE",                 # enrichment data structures used by clusterProfiler
  "GO.db",                # GO ontology itself (needed by simplify())
  "EnhancedVolcano"       # publication-ready volcano plots
)

## ---- 3. Install only what is missing ---------------------------------------
missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) {
  message("\nInstalling CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran)
} else {
  message("\nAll CRAN packages already installed.")
}

missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) {
  message("\nInstalling Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  # update = FALSE: do not silently upgrade unrelated packages (a classic way to
  # break a working Bioconductor installation).
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
} else {
  message("\nAll Bioconductor packages already installed.")
}

## ---- 4. Verification table -------------------------------------------------
all_packages <- c(cran_packages, bioc_packages)
status <- data.frame(
  package   = all_packages,
  installed = vapply(all_packages, requireNamespace, logical(1), quietly = TRUE),
  version   = vapply(
    all_packages,
    function(p) {
      if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
    },
    character(1)
  ),
  stringsAsFactors = FALSE
)

message("\n== Verification ==")
print(status, row.names = FALSE)

n_missing <- sum(!status$installed)
message("\nMissing packages: ", n_missing, " / ", nrow(status))
if (n_missing == 0) {
  message("Environment OK. Next step: source(\"scripts/01_check_environment.R\")")
} else {
  warning("Some packages are still missing. Re-run this script, or send the ",
          "error message you saw to your mentor.", call. = FALSE)
}
