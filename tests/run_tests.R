#!/usr/bin/env Rscript
# =============================================================================
# tests/run_tests.R - offline smoke test for the whole project
# -----------------------------------------------------------------------------
# Runs every test file, prints a PASS/FAIL table, and exits with status 1 if
# anything failed (so CI or a shell can detect it).
#
# WHY THIS EXISTS
#   The full pipeline needs the internet and ~10 minutes. These tests need
#   neither: they generate their own data, so you can verify that the code,
#   the parsing rules and the DESeq2 machinery all work BEFORE downloading 4 MB
#   from GEO - and again after any change you make.
#
# PREREQUISITES
#   source("scripts/00_install_packages.R")     # once
#
# RUN
#   source("tests/run_tests.R")       # from the project root, in RStudio
#   Rscript tests/run_tests.R         # from a terminal
#
# EXPECTED OUTPUT
#   ~20 lines of PASS, then "ALL CHECKS PASSED (n checks)".
# =============================================================================

if (!file.exists("RNAseq-DE-Analysis.Rproj")) {
  stop("Run this from the project root (open RNAseq-DE-Analysis.Rproj first).",
       call. = FALSE)
}

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Packages are not installed yet. Run:\n",
       "  source(\"scripts/00_install_packages.R\")", call. = FALSE)
}

test_files <- c("tests/test_io.R", "tests/test_de_pipeline.R")

all_results <- list()
for (f in test_files) {
  if (!file.exists(f)) {
    stop("Missing test file: ", f, call. = FALSE)
  }
  message("\n", strrep("-", 62))
  message("RUNNING ", f)
  message(strrep("-", 62))

  env <- new.env(parent = globalenv())
  t0  <- Sys.time()
  # sys.source keeps each test in its own environment (no variable leakage).
  sys.source(f, envir = env)
  if (!exists("run_checks", envir = env, inherits = FALSE)) {
    stop("No run_checks() defined in ", f, call. = FALSE)
  }
  df <- env$run_checks()
  message("  finished in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
          " s")
  all_results[[f]] <- cbind(test_file = basename(f), df)
}

results <- do.call(rbind, all_results)
rownames(results) <- NULL

cat("\n", strrep("=", 62), "\n", sep = "")
print(results[, c("test_file", "check", "status")], row.names = FALSE)
cat(strrep("=", 62), "\n", sep = "")

n_fail <- sum(results$status == "FAIL")
n_pass <- sum(results$status == "PASS")

if (n_fail > 0) {
  cat("\nFAILED checks:\n")
  print(results[results$status == "FAIL", c("check", "info")], row.names = FALSE)
  cat("\n", n_fail, " of ", nrow(results), " checks FAILED\n", sep = "")
  quit(status = 1)
}

cat("\nALL CHECKS PASSED (", n_pass, " checks)\n", sep = "")
cat("The code is sound. Now run the real analysis: source(\"run_all.R\")\n")
