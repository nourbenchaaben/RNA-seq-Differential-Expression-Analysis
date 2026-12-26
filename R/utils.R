#!/usr/bin/env Rscript
# =============================================================================
# R/utils.R
# -----------------------------------------------------------------------------
# Shared helpers used by every script in this project.
# Sourced at the top of each phase script:  source("R/utils.R")
#
# Nothing here performs analysis: it only provides a consistent theme, colour
# scheme, file guards, figure-saving wrappers and small formatting helpers.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

## ---- Colour scheme used in EVERY figure ------------------------------------
# Two-group palette: colour-blind safe, print safe, high contrast.
group_colours <- c(healthy = "#1B7837", severe_covid = "#B2182B")
reg_colours   <- c(up = "#B2182B", down = "#2166AC", ns = "grey75")
suffix_shapes <- c(V = 16, C = 17, none = 15)

## ---- Publication theme ------------------------------------------------------
theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(colour = "grey91", linewidth = 0.3),
      strip.background   = element_rect(fill = "grey95", colour = NA),
      plot.title         = element_text(face = "bold", size = base_size + 1),
      plot.subtitle      = element_text(colour = "grey30", size = base_size - 1),
      plot.caption       = element_text(colour = "grey40", size = base_size - 2,
                                        hjust = 0),
      axis.text          = element_text(colour = "black"),
      legend.key         = element_blank()
    )
}

## ---- Guards ----------------------------------------------------------------
# Fail early with a helpful message instead of a cryptic error 200 lines later.
assert_file <- function(path, hint = NULL) {
  if (!file.exists(path)) {
    msg <- paste0("Missing file: ", path)
    if (!is.null(hint)) msg <- paste0(msg, "\n  -> ", hint)
    stop(msg, call. = FALSE)
  }
  invisible(TRUE)
}

## ---- Saving figures --------------------------------------------------------
# One function per graphics system, so every figure lands in figures/ as
# 300 dpi PNG (for GitHub / slides) *and* vector PDF (for publication).
save_figure <- function(plot, filename, width = 7, height = 5, dpi = 300,
                        dir = "figures") {
  if (!inherits(plot, c("ggplot", "patchwork", "gg"))) {
    stop("save_figure() expects a ggplot/patchwork object. ",
         "Use save_base_plot() or save_pheatmap() instead.", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  base     <- sub("\\.(png|pdf|svg)$", "", filename)
  png_path <- file.path(dir, paste0(base, ".png"))
  pdf_path <- file.path(dir, paste0(base, ".pdf"))

  ggsave(png_path, plot, width = width, height = height, dpi = dpi, bg = "white")
  ggsave(pdf_path, plot, width = width, height = height, bg = "white")
  message("  figure: ", png_path, "  (+ .pdf)")
  invisible(c(png = png_path, pdf = pdf_path))
}

# For base-graphics plots (plotMA, plotDispEsts, boxplot ...): pass a FUNCTION
# that draws the plot, e.g. save_base_plot(function() plotMA(res), "Fig9_ma")
save_base_plot <- function(draw_fun, filename, width = 6, height = 5, dpi = 300,
                           dir = "figures") {
  if (!is.function(draw_fun)) {
    stop("save_base_plot() needs a function, e.g. function() plotMA(res).",
         call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  base     <- sub("\\.(png|pdf)$", "", filename)
  png_path <- file.path(dir, paste0(base, ".png"))
  pdf_path <- file.path(dir, paste0(base, ".pdf"))

  grDevices::png(png_path, width = width * dpi, height = height * dpi, res = dpi)
  draw_fun()
  grDevices::dev.off()

  grDevices::pdf(pdf_path, width = width, height = height)
  draw_fun()
  grDevices::dev.off()

  message("  figure: ", png_path, "  (+ .pdf)")
  invisible(c(png = png_path, pdf = pdf_path))
}

# For pheatmap objects (they contain a gtable, not a ggplot).
save_pheatmap <- function(ph, filename, width = 8, height = 7, dpi = 300,
                          dir = "figures") {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  base     <- sub("\\.(png|pdf)$", "", filename)
  png_path <- file.path(dir, paste0(base, ".png"))
  pdf_path <- file.path(dir, paste0(base, ".pdf"))

  grDevices::png(png_path, width = width * dpi, height = height * dpi, res = dpi)
  grid::grid.newpage(); grid::grid.draw(ph$gtable)
  grDevices::dev.off()

  grDevices::pdf(pdf_path, width = width, height = height)
  grid::grid.newpage(); grid::grid.draw(ph$gtable)
  grDevices::dev.off()

  message("  figure: ", png_path, "  (+ .pdf)")
  invisible(c(png = png_path, pdf = pdf_path))
}

## ---- Formatting helpers ----------------------------------------------------
fmt_int <- function(x) formatC(x, big.mark = ",", format = "d")

fmt_p <- function(p) {
  ifelse(
    is.na(p), "NA",
    ifelse(p < 1e-300, "< 1e-300",
           ifelse(p < 0.001,
                  formatC(p, format = "e", digits = 2),
                  formatC(p, format = "f", digits = 3)))
  )
}

## ---- Typed loaders ---------------------------------------------------------
# Centralised so that factor levels are identical in every script. A mismatch
# in factor levels is the #1 cause of "contrast" errors in DESeq2.
load_metadata <- function(path = "data/processed/sample_metadata.csv") {
  assert_file(path, "Run scripts/02_download_data.R first.")
  meta <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  meta$group  <- factor(meta$group,  levels = c("healthy", "severe_covid"))
  meta$suffix <- factor(meta$suffix, levels = c("V", "C", "none"))
  meta
}

load_counts <- function(path = "data/processed/counts_raw.rds") {
  assert_file(path, "Run scripts/02_download_data.R first.")
  counts <- readRDS(path)
  storage.mode(counts) <- "double"
  counts
}

load_de_table <- function(path = "results/tables/DE_full.csv") {
  assert_file(path, "Run scripts/05_differential_expression.R first.")
  utils::read.csv(path, stringsAsFactors = FALSE)
}

## ---- CPM (used for QC descriptions only, never for DE) ---------------------
calc_cpm <- function(counts) {
  lib <- colSums(counts)
  sweep(counts, 2, lib, "/") * 1e6
}

## ---- Low-count filtering ---------------------------------------------------
# The rule lives here so that it can be unit-tested and reused consistently.
# IMPORTANT: it looks only at counts, never at a p-value. Filtering on the test
# result would bias the null distribution and invalidate the FDR.
filter_low_counts <- function(counts, min_count = 10, min_samples = NULL) {
  if (is.null(min_samples)) {
    stop("min_samples must be given (normally the size of the smaller group).",
         call. = FALSE)
  }
  rowSums(counts >= min_count) >= min_samples
}
