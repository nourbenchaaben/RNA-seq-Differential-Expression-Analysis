#!/usr/bin/env Rscript
# =============================================================================
# scripts/05_differential_expression.R    PHASE 5 - DIFFERENTIAL EXPRESSION
# -----------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
#   1. Defines the statistical model (design ~ group) and runs DESeq().
#   2. Extracts the contrast severe_covid vs healthy (Wald test).
#   3. Applies log2 fold-change shrinkage (apeglm) for ranking and visualisation.
#   4. Applies explicit significance thresholds and splits up/down-regulated genes.
#   5. Runs a sensitivity analysis on the only technical covariate available.
#   6. Writes publication-ready result tables + a machine-generated key-results
#      file used by the README and the report.
#
# THE STATISTICS IN ONE PARAGRAPH
#   For each gene, DESeq2 fits a negative binomial GLM with a size-factor offset
#   and a dispersion estimated by sharing information across genes (empirical
#   Bayes). The contrast is tested with a Wald test. Because ~20,000 genes are
#   tested, raw p-values are adjusted with Benjamini-Hochberg to control the
#   false discovery rate (FDR): among genes called significant, we expect <= 5%
#   to be false positives. Shrinkage then re-estimates log2FC with a prior that
#   pulls noisy estimates towards zero, so that ranking by fold change is not
#   driven by genes with very low counts.
#
# INPUT   data/processed/dds_filtered.rds
# OUTPUT  data/processed/dds_de.rds
#         results/tables/DE_full.csv, DE_up.csv, DE_down.csv, DE_summary.csv
#         results/tables/DE_sensitivity_suffix.csv
#         results/tables/key_results.md
#         figures/Fig7_dispersion.{png,pdf}
#
# RUN     source("scripts/05_differential_expression.R")
# =============================================================================

source("R/utils.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
})

assert_file("data/processed/dds_filtered.rds",
            "Run scripts/03_qc_filtering.R first.")
dds  <- readRDS("data/processed/dds_filtered.rds")
meta <- load_metadata()

padj_cut <- 0.05     # FDR threshold
lfc_cut  <- 1        # |log2FC| >= 1  <=>  at least a 2-fold change

message("== Phase 5: differential expression ==")
message("  design      : ", paste(deparse(DESeq2::design(dds)), collapse = " "))
message("  reference   : ", levels(dds$group)[1], " (healthy)")
message("  group sizes : ",
        paste(names(table(dds$group)), table(dds$group), sep = "=", collapse = ", "))
message("  genes tested: ", fmt_int(nrow(dds)))

# ---------------------------------------------------------------------------
# 1. Fit the model
# ---------------------------------------------------------------------------
# DESeq() does three things, in this order:
#   (a) estimate size factors (median-of-ratios normalisation),
#   (b) estimate per-gene dispersion, then shrink it towards a fitted trend,
#   (c) fit the GLM and test coefficients (Wald test).
dds <- DESeq2::DESeq(dds, quiet = FALSE)
saveRDS(dds, "data/processed/dds_de.rds")

sf <- DESeq2::sizeFactors(dds)
message("\nSize factors: min ", round(min(sf), 3), ", max ", round(max(sf), 3))
message("  correlation size factor vs library size: ",
        round(stats::cor(sf, colSums(SummarizedExperiment::assay(dds))), 3))
message("  (close to 1 means library size dominates the normalisation, as expected)")

## Fig 7 - dispersion estimates -------------------------------------------
# Points = per-gene estimates; red line = fitted trend; blue = final shrunken
# values. If the final values sat far from the trend, the empirical-Bayes
# shrinkage would be doing too much work (a diagnostic of model misfit).
save_base_plot(
  function() {
    graphics::par(mar = c(4.2, 4.2, 2, 1))
    DESeq2::plotDispEsts(dds, main = "Dispersion estimates")
  },
  "Fig7_dispersion", width = 6.5, height = 5
)

# ---------------------------------------------------------------------------
# 2. Extract the contrast
# ---------------------------------------------------------------------------
res_names <- DESeq2::resultsNames(dds)
coef_name <- grep("^group_", res_names, value = TRUE)
if (length(coef_name) != 1) {
  stop("Expected exactly one group coefficient, found: ",
       paste(coef_name, collapse = ", "), call. = FALSE)
}
message("\nCoefficient tested: ", coef_name)

res <- DESeq2::results(dds, contrast = c("group", "severe_covid", "healthy"),
                       alpha = padj_cut)
res_shrunk <- DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm",
                                quiet = TRUE)

de <- data.frame(
  gene            = rownames(res_shrunk),
  baseMean        = res_shrunk$baseMean,
  log2FoldChange  = res_shrunk$log2FoldChange,   # shrunk (apeglm)
  log2FC_MLE      = res$log2FoldChange,          # unshrunken maximum likelihood
  lfcSE           = res_shrunk$lfcSE,
  stat            = res_shrunk$stat,
  pvalue          = res_shrunk$pvalue,
  padj            = res_shrunk$padj,
  stringsAsFactors = FALSE
)

de$regulation <- dplyr::case_when(
  !is.na(de$padj) & de$padj < padj_cut & de$log2FoldChange >=  lfc_cut ~ "up",
  !is.na(de$padj) & de$padj < padj_cut & de$log2FoldChange <= -lfc_cut ~ "down",
  TRUE ~ "ns"
)
de <- de[order(de$padj, -abs(de$log2FoldChange), na.last = TRUE), ]
rownames(de) <- NULL

# ---------------------------------------------------------------------------
# 3. Counts and tables
# ---------------------------------------------------------------------------
n_tested      <- sum(!is.na(de$pvalue))
n_padj        <- sum(!is.na(de$padj))
n_sig_padj    <- sum(de$padj < padj_cut, na.rm = TRUE)
n_sig_small   <- sum(de$padj < padj_cut & abs(de$log2FoldChange) < lfc_cut, na.rm = TRUE)
n_up          <- sum(de$regulation == "up")
n_down        <- sum(de$regulation == "down")
n_filtered    <- nrow(de) - n_padj   # NA padj = removed by independent filtering

utils::write.csv(de, "results/tables/DE_full.csv", row.names = FALSE)
utils::write.csv(de[de$regulation == "up", ],   "results/tables/DE_up.csv",   row.names = FALSE)
utils::write.csv(de[de$regulation == "down", ], "results/tables/DE_down.csv", row.names = FALSE)

de_summary <- data.frame(
  metric = c("genes in matrix (after low-count filter)",
             "genes with a testable p-value",
             "genes retained after independent filtering",
             "genes with padj < 0.05 (any effect size)",
             "genes with padj < 0.05 but |log2FC| < 1",
             "up-regulated (padj < 0.05 and log2FC >= 1)",
             "down-regulated (padj < 0.05 and log2FC <= -1)",
             "total DE genes at both thresholds"),
  value = c(nrow(de), n_tested, n_padj, n_sig_padj, n_sig_small, n_up, n_down,
            n_up + n_down),
  stringsAsFactors = FALSE
)
utils::write.csv(de_summary, "results/tables/DE_summary.csv", row.names = FALSE)

message("\n== DE summary ==")
print(de_summary, row.names = FALSE)

message("\nTop 15 genes by adjusted p-value:")
print(utils::head(de[, c("gene", "baseMean", "log2FoldChange", "padj", "regulation")], 15),
      row.names = FALSE)

# Independent filtering explained (it surprises every student once):
message("\n", fmt_int(n_filtered), " genes have padj = NA because DESeq2's ",
        "independent filtering removed them: genes with very low counts cannot ",
        "reach significance after multiple-testing correction, so testing them ",
        "only costs power for the rest. This is decided from baseMean alone ",
        "(independent of the p-value), so it does not bias the FDR.")

# ---------------------------------------------------------------------------
# 4. Sensitivity analysis: does the candidate technical covariate matter?
# ---------------------------------------------------------------------------
# If the suffix (derived from sample titles) were a real batch that is crossed
# with group, it could inflate or mask differences. We test it only when it is
# identifiable (all four group x suffix cells non-empty).
ct <- table(dds$group, dds$suffix)
message("\nSensitivity check - group x suffix table:")
print(ct)

sens_rows <- data.frame(
  analysis = "primary (~ group)",
  n_up = n_up, n_down = n_down,
  note = "design used for all reported results",
  stringsAsFactors = FALSE
)

if (all(ct > 0) && nlevels(droplevels(dds$suffix)) > 1) {
  message("  suffix is crossed with group -> model ~ suffix + group is identifiable; fitting it.")
  dds_adj <- DESeq2::DESeqDataSetFromMatrix(
    countData = SummarizedExperiment::assay(dds),
    colData   = as.data.frame(SummarizedExperiment::colData(dds)),
    design    = ~ suffix + group
  )
  dds_adj <- DESeq2::DESeq(dds_adj, quiet = TRUE)
  res_adj <- DESeq2::results(dds_adj, contrast = c("group", "severe_covid", "healthy"),
                             alpha = padj_cut)
  adj <- data.frame(gene = rownames(res_adj),
                    padj_adj = res_adj$padj,
                    lfc_adj  = res_adj$log2FoldChange)
  cmp <- dplyr::inner_join(de[, c("gene", "log2FoldChange", "padj", "regulation")],
                           adj, by = "gene")
  cmp$regulation_adj <- ifelse(
    !is.na(cmp$padj_adj) & cmp$padj_adj < padj_cut & cmp$lfc_adj >=  lfc_cut, "up",
    ifelse(!is.na(cmp$padj_adj) & cmp$padj_adj < padj_cut & cmp$lfc_adj <= -lfc_cut,
           "down", "ns"))

  r_lfc  <- stats::cor(cmp$log2FoldChange, cmp$lfc_adj, use = "complete.obs",
                       method = "spearman")
  agree  <- mean(cmp$regulation == cmp$regulation_adj)

  utils::write.csv(cmp, "results/tables/DE_sensitivity_suffix.csv", row.names = FALSE)
  sens_rows <- rbind(sens_rows, data.frame(
    analysis = "sensitivity (~ suffix + group)",
    n_up = sum(cmp$regulation_adj == "up"),
    n_down = sum(cmp$regulation_adj == "down"),
    note = paste0("Spearman rho(LFC) = ", round(r_lfc, 3),
                  "; label agreement = ", round(100 * agree, 1), "%"),
    stringsAsFactors = FALSE))

  message("  Spearman rho between LFCs: ", round(r_lfc, 3))
  message("  label agreement: ", round(100 * agree, 1), "%")
  message("  -> reported in the results as a robustness check, not as the main result.")
} else {
  message("  suffix is nested in group -> NOT identifiable as a covariate.")
  message("  Adding it would make the model rank-deficient, so we document this as a",
          " limitation instead of 'correcting' it.")
  sens_rows <- rbind(sens_rows, data.frame(
    analysis = "sensitivity (~ suffix + group)",
    n_up = NA_integer_, n_down = NA_integer_,
    note = "not estimable: suffix is nested within group (confounded)",
    stringsAsFactors = FALSE))
}
utils::write.csv(sens_rows, "results/tables/DE_sensitivity_summary.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# 5. Technical diagnostic: Cook's distance
# ---------------------------------------------------------------------------
# DESeq2 uses Cook's distance to stop single samples from driving a gene's call.
# Samples whose average Cook's distance is high deserve a look in the report.
cooks <- SummarizedExperiment::assays(dds)[["cooks"]]
if (!is.null(cooks)) {
  mean_cooks <- sort(colMeans(cooks), decreasing = TRUE)
  message("\nMean Cook's distance (top 5 samples):")
  print(round(utils::head(mean_cooks, 5), 4))
  utils::write.csv(data.frame(sample_id = names(mean_cooks),
                              mean_cooks_distance = as.numeric(mean_cooks)),
                   "results/tables/qc_cooks_distance.csv", row.names = FALSE)
}

# ---------------------------------------------------------------------------
# 6. Machine-generated key results (used by README and report)
# ---------------------------------------------------------------------------
top_up   <- utils::head(de$gene[de$regulation == "up"], 10)
top_down <- utils::head(de$gene[de$regulation == "down"], 10)

key_md <- c(
  "# Key results (auto-generated by scripts/05_differential_expression.R)",
  "",
  paste0("*Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "*"),
  "",
  "| Metric | Value |",
  "|---|---|",
  paste0("| Contrast | severe COVID-19 vs healthy |"),
  paste0("| Samples | ", ncol(dds), " (", sum(dds$group == "severe_covid"),
         " severe, ", sum(dds$group == "healthy"), " healthy) |"),
  paste0("| Genes tested after filtering | ", fmt_int(nrow(de)), " |"),
  paste0("| DE genes (FDR < 0.05, any effect) | ", fmt_int(n_sig_padj), " |"),
  paste0("| Up-regulated (FDR < 0.05, log2FC >= 1) | ", fmt_int(n_up), " |"),
  paste0("| Down-regulated (FDR < 0.05, log2FC <= -1) | ", fmt_int(n_down), " |"),
  paste0("| Total at both thresholds | ", fmt_int(n_up + n_down), " |"),
  "",
  paste0("**Top up-regulated:** ", paste(top_up, collapse = ", ")),
  "",
  paste0("**Top down-regulated:** ", paste(top_down, collapse = ", ")),
  "",
  "> Paste this block into the README *Results* section after running the pipeline."
)
writeLines(key_md, "results/tables/key_results.md")

message("\nDone. Wrote dds_de.rds, 6 tables (incl. key_results.md) and 1 figure.")
message("Next: source(\"scripts/06_visualization.R\")")
