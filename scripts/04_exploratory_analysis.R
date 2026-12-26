#!/usr/bin/env Rscript
# =============================================================================
# scripts/04_exploratory_analysis.R   PHASE 4 - EXPLORATORY DATA ANALYSIS
# -----------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
#   1. Variance-stabilising transformation (blind = FALSE) - the transformation
#      used for all downstream visualisation and clustering.
#   2. PCA (PC1-PC4) with the percentage of variance explained.
#   3. Sample-to-sample Spearman correlation heatmap + hierarchical clustering.
#   4. Quantifies how well unsupervised structure matches the biological groups.
#
# Biological question: do the samples group by disease status, is there obvious
# substructure (technical or biological), and are any samples inconsistent with
# their label?
#
# INPUT   data/processed/dds_filtered.rds, sample_metadata.csv
# OUTPUT  data/processed/vsd.rds
#         results/tables/pca_scores.csv
#         results/tables/eda_clustering_check.csv
#         figures/Fig5_pca_vst.{png,pdf}
#         figures/Fig6_sample_correlation_heatmap.{png,pdf}
#
# RUN     source("scripts/04_exploratory_analysis.R")
# =============================================================================

source("R/utils.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(pheatmap)
  library(patchwork)
})

assert_file("data/processed/dds_filtered.rds",
            "Run scripts/03_qc_filtering.R first.")
dds  <- readRDS("data/processed/dds_filtered.rds")
meta <- load_metadata()

# ---------------------------------------------------------------------------
# 1. Variance-stabilising transformation
# ---------------------------------------------------------------------------
# WHY a transformation at all?
#   Raw counts have variance proportional to their mean (a gene at 10,000 counts
#   is far noisier in absolute terms than a gene at 10). Euclidean distance and
#   PCA assume roughly constant variance, so they would be dominated by the
#   most-expressed genes. VST (like rlog) applies a log-like transform that
#   stabilises variance ACROSS the expression range, while remaining monotone.
#
# WHY blind = FALSE here (and TRUE in phase 3)?
#   For the DE model we know the design; using it makes the transformation
#   slightly more efficient for visualisation. Phase 3 QC stayed blind so that
#   the unsupervised check could not be contaminated by the labels.
message("== Phase 4: exploratory analysis ==")
vsd <- DESeq2::vst(dds, blind = FALSE)
saveRDS(vsd, "data/processed/vsd.rds")

mat <- SummarizedExperiment::assay(vsd)
message("  VST matrix: ", fmt_int(nrow(mat)), " genes x ", ncol(mat), " samples")

# ---------------------------------------------------------------------------
# 2. PCA
# ---------------------------------------------------------------------------
rv  <- matrixStats::rowVars(mat)
sel <- order(rv, decreasing = TRUE)[seq_len(min(500, length(rv)))]
pca <- stats::prcomp(t(mat[sel, , drop = FALSE]))
pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_df <- data.frame(sample_id = rownames(pca$x), pca$x[, 1:6],
                     check.names = FALSE) |>
  dplyr::left_join(meta[, c("sample_id", "group", "suffix", "title")],
                   by = "sample_id")

pc_labs <- paste0("PC", 1:6, " (", round(pct[1:6], 1), "%)")

make_pca_panel <- function(xpc, ypc, title) {
  ggplot(pca_df, aes(.data[[xpc]], .data[[ypc]],
                     colour = group, shape = suffix)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_point(size = 2.6, alpha = 0.9) +
    stat_ellipse(aes(group = group), type = "norm", level = 0.95,
                 linetype = "dashed", linewidth = 0.4, show.legend = FALSE) +
    scale_colour_manual(values = group_colours, name = "Group") +
    scale_shape_manual(values = suffix_shapes, name = "Title suffix") +
    labs(title = title, x = pc_labs[as.integer(sub("PC", "", xpc))],
         y = pc_labs[as.integer(sub("PC", "", ypc))]) +
    theme_pub()
}

pca_main <- make_pca_panel("PC1", "PC2", "A  PC1 vs PC2") +
  make_pca_panel("PC3", "PC4", "B  PC3 vs PC4") +
  patchwork::plot_layout(guides = "collect")
save_figure(pca_main, "Fig5_pca_vst", width = 10, height = 4.8)

# Numbers behind the picture
centroids <- pca_df |>
  dplyr::group_by(group) |>
  dplyr::summarise(across(c(PC1, PC2, PC3), mean), .groups = "drop")
message("\nGroup centroids on PC1-PC3:")
print(as.data.frame(centroids), row.names = FALSE)

dist_pc <- stats::dist(pca_df[, c("PC1", "PC2")])
within  <- c(stats::dist(pca_df[pca_df$group == "healthy", c("PC1", "PC2")]),
             stats::dist(pca_df[pca_df$group == "severe_covid", c("PC1", "PC2")]))
between <- as.numeric(dist(centroids[, c("PC1", "PC2")]))
message("  median within-group distance (PC1-PC2): ", round(stats::median(within), 1))
message("  between-group centroid distance      : ", round(between, 1))

# ---------------------------------------------------------------------------
# 3. Sample-to-sample correlation heatmap
# ---------------------------------------------------------------------------
# Spearman correlation is rank-based, so it is robust to residual non-linearity
# and to a few very high-expression genes.
cor_mat <- stats::cor(mat, method = "spearman")

ann_col <- data.frame(Group = meta$group, Suffix = meta$suffix,
                      row.names = meta$sample_id)
ph <- pheatmap::pheatmap(
  cor_mat,
  annotation_col = ann_col,
  annotation_row = ann_col,
  col = grDevices::colorRampPalette(c("white", "#FEE0B6", "#B2182B"))(100),
  breaks = seq(min(cor_mat), 1, length.out = 101),
  fontsize = 7, border_col = NA,
  main = "Sample-to-sample Spearman correlation (VST)",
  silent = TRUE
)
save_pheatmap(ph, "Fig6_sample_correlation_heatmap", width = 9, height = 8)

# ---------------------------------------------------------------------------
# 4. Does unsupervised clustering recover the labels?
# ---------------------------------------------------------------------------
hc <- stats::hclust(stats::dist(t(mat)), method = "average")
clusters <- stats::cutree(hc, k = 2)
ct <- table(cluster = clusters, group = meta$group)
print(ct)

# Concordance between the 2 unsupervised clusters and the biological groups.
agree <- sum(apply(ct, 1, max)) / sum(ct)
message("\nUnsupervised 2-cluster solution vs true group: ",
        round(100 * agree, 1), "% concordance")

clust_tbl <- as.data.frame.matrix(ct)
clust_tbl <- cbind(cluster = rownames(clust_tbl), clust_tbl)

# ---------------------------------------------------------------------------
# 5. Save
# ---------------------------------------------------------------------------
utils::write.csv(pca_df[, c("sample_id", "group", "suffix", paste0("PC", 1:6))],
                 "results/tables/pca_scores.csv", row.names = FALSE)
utils::write.csv(data.frame(PC = paste0("PC", seq_along(pct)),
                            pct_variance_explained = round(pct, 2)),
                 "results/tables/pca_variance.csv", row.names = FALSE)
utils::write.csv(clust_tbl, "results/tables/eda_clustering_check.csv", row.names = FALSE)

message("\nVariance explained: ",
        paste(paste0("PC", 1:4, "=", round(pct[1:4], 1), "%"), collapse = ", "))
message("Done. Wrote vsd.rds, 2 tables and 2 figures.")
message("Next: source(\"scripts/05_differential_expression.R\")")
