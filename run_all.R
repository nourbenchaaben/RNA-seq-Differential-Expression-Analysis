#!/usr/bin/env Rscript
# =============================================================================
# run_all.R
# -----------------------------------------------------------------------------
# Runs the whole analysis from a clean checkout, in order, and stops at the
# first failure. Every phase is idempotent: re-running overwrites its outputs.
#
# USAGE (from the project root, in RStudio or a terminal)
#   source("run_all.R")        # interactive
#   Rscript run_all.R          # batch
#
# PREREQUISITES
#   source("scripts/00_install_packages.R")   # once
#
# TOTAL RUNTIME
#   download ~1 min (first time only) | QC/EDA ~2 min | DESeq2 ~1-3 min
#   figures ~1 min | enrichment ~3-8 min (GSEA dominates)
# =============================================================================

t_start <- Sys.time()

phases <- c(
  "02_download_data.R",
  "03_qc_filtering.R",
  "04_exploratory_analysis.R",
  "05_differential_expression.R",
  "06_visualization.R",
  "07_enrichment.R",
  "08_summary.R"
)

message("Working directory: ", getwd())
if (!file.exists("RNAseq-DE-Analysis.Rproj")) {
  warning("You do not seem to be in the project root. ",
          "Open RNAseq-DE-Analysis.Rproj first, then re-run.", call. = FALSE)
}

timings <- data.frame(phase = character(), minutes = numeric(),
                      stringsAsFactors = FALSE)

for (p in phases) {
  path <- file.path("scripts", p)
  if (!file.exists(path)) stop("Missing script: ", path, call. = FALSE)

  message("\n", strrep("=", 70))
  message("RUNNING ", p)
  message(strrep("=", 70))

  t0 <- Sys.time()
  # sys.source() runs the script in its own environment, so a variable created
  # in one phase cannot silently leak into the next one.
  sys.source(path, envir = new.env(parent = globalenv()))
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  timings <- rbind(timings, data.frame(phase = p, minutes = round(mins, 2)))
}

# Capture warnings produced by the phases (e.g. non-integer counts) too.
utils::write.csv(timings, "results/tables/run_timings.csv", row.names = FALSE)

message("\n", strrep("=", 70))
message("PIPELINE COMPLETE in ",
        round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1),
        " minutes")
message(strrep("=", 70))
print(timings, row.names = FALSE)

# ---- render the report so that one command produces every deliverable -------
if (requireNamespace("rmarkdown", quietly = TRUE) &&
    file.exists("report/analysis_report.Rmd")) {
  message("\nRendering the report ...")
  ok <- tryCatch({
    rmarkdown::render("report/analysis_report.Rmd", quiet = TRUE)
    TRUE
  }, error = function(e) {
    message("  report rendering failed: ", conditionMessage(e))
    FALSE
  })
  if (ok) message("  report/analysis_report.html")
}

message("\nOutputs:")
message("  results/tables/  (DE, QC, GO tables + key_results.md)")
message("  figures/         (PNG 300 dpi + PDF)")
message("  report/analysis_report.html")
message("\nNext steps:")
message("  1. paste results/tables/key_results.md into the README 'Results' section")
message("  2. commit everything except data/  (git status, then git add -A)")
