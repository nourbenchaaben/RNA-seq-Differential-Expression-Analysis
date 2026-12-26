#!/usr/bin/env Rscript
# =============================================================================
# scripts/08_summary.R      PHASE 8 - REPRODUCIBILITY RECORD
# -----------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
#   1. Records the exact software environment (session info + package versions).
#   2. Builds a manifest of every figure and every result table, with a check
#      that the file actually exists (so a missing output is visible, not
#      silently absent from the report).
#   3. Prints a final checklist.
#
# INPUT   everything produced by phases 2-7
# OUTPUT  docs/session_info.txt
#         results/tables/package_versions.csv
#         results/tables/figure_manifest.csv
#         results/tables/output_inventory.csv
#
# RUN     source("scripts/08_summary.R")
# =============================================================================

source("R/utils.R")

message("== Phase 8: reproducibility record ==")
dir.create("docs", recursive = TRUE, showWarnings = FALSE)

## ---- 1. Session information -----------------------------------------------
si <- sessioninfo::session_info()
writeLines(
  c(
    "RNA-seq Differential Expression Analysis - analysis session",
    paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("R version:", R.version.string),
    paste("Platform :", R.version$platform),
    paste("Dataset  : NCBI GEO GSE171110"),
    "",
    capture.output(si)
  ),
  "docs/session_info.txt"
)
message("  wrote docs/session_info.txt")

pkgs <- si$packages
utils::write.csv(pkgs[, c("package", "loadedversion", "date", "source")],
                 "results/tables/package_versions.csv", row.names = FALSE)

## ---- 2. Figure manifest ----------------------------------------------------
figures <- data.frame(
  figure = c("Fig1_library_sizes", "Fig2_expression_distributions",
             "Fig3_pca_qc", "Fig4_sample_distance_heatmap",
             "Fig5_pca_vst", "Fig6_sample_correlation_heatmap",
             "Fig7_dispersion", "Fig8_volcano", "Fig8b_volcano_ggplot",
             "Fig9_ma_plot", "Fig10_heatmap_top50", "Fig11_bar_up_down",
             "Fig12_go_bp_up", "Fig13_go_bp_down", "Fig14_gsea_go_bp",
             "Fig15_positive_control_genes"),
  script = c(rep("03_qc_filtering.R", 4),
             rep("04_exploratory_analysis.R", 2),
             "05_differential_expression.R",
             rep("06_visualization.R", 4),
             rep("07_enrichment.R", 4)),
  caption = c(
    "Library size per sample",
    "Per-sample expression distributions (log2 CPM)",
    "QC PCA on variance-stabilised counts, blind to group",
    "Sample-to-sample distance heatmap",
    "PCA of VST expression, PC1-PC4",
    "Sample-to-sample Spearman correlation",
    "Dispersion estimates and fitted trend",
    "Volcano plot (EnhancedVolcano)",
    "Volcano plot (hand-built ggplot2)",
    "MA plot",
    "Heatmap of the top DE genes",
    "Up- and down-regulated gene counts",
    "GO Biological Process, up-regulated genes",
    "GO Biological Process, down-regulated genes",
    "GSEA on the full ranked list",
    "Positive-control genes from the source publication"),
  stringsAsFactors = FALSE
)
figures$png_exists <- file.exists(file.path("figures", paste0(figures$figure, ".png")))
figures$pdf_exists <- file.exists(file.path("figures", paste0(figures$figure, ".pdf")))
utils::write.csv(figures, "results/tables/figure_manifest.csv", row.names = FALSE)

## ---- 3. Inventory of all outputs -------------------------------------------
tables <- list.files("results/tables", pattern = "\\.(csv|md)$", full.names = TRUE)
inventory <- data.frame(
  file = tables,
  size_kb = round(file.size(tables) / 1024, 1),
  modified = format(file.info(tables)$mtime, "%Y-%m-%d %H:%M"),
  stringsAsFactors = FALSE
)
utils::write.csv(inventory, "results/tables/output_inventory.csv", row.names = FALSE)

## ---- 4. Final checklist ----------------------------------------------------
message("\n== Deliverables checklist ==")
message("  result tables : ", length(tables))
message("  figures (PNG) : ", sum(figures$png_exists), " / ", nrow(figures))
message("  figures (PDF) : ", sum(figures$pdf_exists), " / ", nrow(figures))

missing_fig <- figures$figure[!figures$png_exists]
if (length(missing_fig) > 0) {
  message("  missing figures: ", paste(missing_fig, collapse = ", "))
  message("  (a missing enrichment figure usually means no term passed FDR - ",
          "check the console output of scripts/07_enrichment.R)")
}

required <- c("DE_full.csv", "DE_up.csv", "DE_down.csv", "DE_summary.csv",
              "key_results.md", "figure_manifest.csv")
present <- file.exists(file.path("results/tables", required))
if (all(present)) {
  message("  core outputs  : all present")
} else {
  message("  core outputs missing: ",
          paste(required[!present], collapse = ", "))
}

message("\nNext: knit the report ->  rmarkdown::render(\"report/analysis_report.Rmd\")")
message("Then: copy results/tables/key_results.md into the README 'Results' section.")
