#!/usr/bin/env Rscript
# =============================================================================
# tests/helpers.R - a 20-line assertion framework
# -----------------------------------------------------------------------------
# Deliberately dependency-free: no testthat, so the tests run immediately after
# the packages in scripts/00_install_packages.R, even offline.
#
# Each check() returns a one-row data.frame; a test file collects them with
# rbind and returns the result from run_checks().
# =============================================================================

check <- function(condition, label, info = "") {
  ok <- isTRUE(condition)
  data.frame(
    check  = label,
    status = if (ok) "PASS" else "FAIL",
    info   = as.character(info),
    stringsAsFactors = FALSE
  )
}

check_equal <- function(actual, expected, label, tol = 1e-6) {
  ok <- isTRUE(all.equal(actual, expected, tolerance = tol,
                         check.attributes = FALSE))
  check(ok, label,
        info = if (ok) "" else paste("expected:", paste(utils::head(expected, 3), collapse = ","),
                                     "| got:", paste(utils::head(actual, 3), collapse = ",")))
}

check_close <- function(actual, expected, label, tol = 1e-6) {
  ok <- isTRUE(abs(actual - expected) <= tol)
  check(ok, label, info = if (ok) "" else paste("expected", expected, "got", actual))
}

# Print a compact table and return it invisibly.
report <- function(df) {
  print(df[, c("check", "status")], row.names = FALSE)
  invisible(df)
}
