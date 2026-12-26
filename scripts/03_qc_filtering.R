#!/usr/bin/env Rscript
# =============================================================================
# scripts/03_qc_filtering.R           PHASE 3 - QUALITY CONTROL & FILTERING
# -----------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
#   1. Missing-value and library-size checks.
#   2. Low-expression filtering with an explicitly justified rule.
#   3. Unsupervised overview: VST -> PCA + sample-to-sample distance heatmap.
#   4. Outlier diagnostics (median distance to other samples, MAD rule).
#   5. Confounding diagnostics for the only technical variable we can derive
#      from the metadata (the sample-title suffix). We test it; we do not
#      silently adjust for it.
#
# INPUT   data/processed/counts_raw.rds, data/processed/sample_metadata.csv
# OUTPUT  data/processed/dds_filtered.rds
#         data/processed/vsd_qc.rds
#         results/tables/qc_library_sizes.csv
#         results/tables/qc_filtering_summary.csv
#         results/tables/qc_batch_proxy_check.csv
#         figures/Fig1_library_sizes.{png,pdf}
#         figures/Fig2_expression_distributions.{png,pdf}
#         figures/Fig3_pca_qc.{png,pdf}
#         figures/Fig4_sample_distance_heatmap.{png,pdf}
#
# RUN     source("scripts/03_qc_filtering.R")
# =============================================================================

source("R/utils.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
})

counts <- load_counts()
meta   <- load_metadata()
stopifnot(identical(colnames(counts), meta$sample_id))

# ---------------------------------------------------------------------------
# 1. Basic checks
# ---------------------------------------------------------------------------
message("== Phase 3: quality control ==")
message("  matrix: ", fmt_int(nrow(counts)), " genes x ", ncol(counts), " samples")
message("  missing values: ", sum(is.na(counts)))

lib_size        <- colSums(counts)
genes_detected  <- colSums(counts > 0)
frac_zero_gene  <- rowMeans(counts == 0)      # fraction of samples with 0 counts

log2cpm <- log2(calc_cpm(counts) + 1)

qc <- data.frame(
  sample_id      = colnames(counts),
  lib_size       = as.numeric(lib_size),
  genes_detected = as.numeric(genes_detected),
  frac_zero_genes = as.numeric(colMeans(counts > 0)),
  median_log2cpm = apply(log2cpm, 2, stats::median)
)
qc <- dplyr::left_join(qc, meta[, c("sample_id", "group", "suffix")], by = "sample_id")

message("\nLibrary sizes (millions of counts):")
print(round(tapply(qc$lib_size, qc$group, summary) / 1e6, 2))

# ---------------------------------------------------------------------------
# 2. Low-expression filtering
# ---------------------------------------------------------------------------
# RULE: keep a gene if it reaches >= 10 counts in at least N samples, where N is
# the size of the SMALLER group (here 10).
#
# WHY: DESeq2's dispersion estimate for a gene needs within-group replication.
# A gene detected in fewer samples than the smaller group cannot have a stable
# within-group variance, and would only add noise to the multiple-testing
# burden. "10 counts" is a conventional, defensible floor (~10 reads is enough
# to be more than sequencing noise for a typical 3 kb gene).
#
# This filter is INDEPENDENT of the group label (it does not select genes by
# p-value), which is what makes it statistically acceptable. Filtering on the
# test result would bias the null distribution.
min_count   <- 10
min_samples <- min(table(meta$group))
keep <- filter_low_counts(counts, min_count = min_count,
                          min_samples = min_samples)
message("\nFiltering rule: >= ", min_count, " counts in >= ", min_samples, " samples")
message("  genes before: ", fmt_int(nrow(counts)))
message("  genes removed (all-zero): ", fmt_int(sum(rowSums(counts) == 0)))
message("  genes kept: ", fmt_int(sum(keep)),
        "  (", round(100 * mean(keep), 1), "% of the matrix)")

filter_summary <- data.frame(
  step = c("genes in deposited matrix",
           "genes with zero counts in all samples",
           paste0("genes passing >= ", min_count, " counts in >= ", min_samples, " samples")),
  n_genes = c(nrow(counts), sum(rowSums(counts) == 0), sum(keep)),
  stringsAsFactors = FALSE
)

counts_f <- counts[keep, , drop = FALSE]

# ---------------------------------------------------------------------------
# 3. DESeq2 object + variance-stabilising transformation (unsupervised QC)
# ---------------------------------------------------------------------------
# blind = TRUE for QC: the transformation must NOT use the group labels,
# otherwise a PCA drawn from it would be circular ("the groups separate because
# the transformation was told about the groups").
dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = counts_f,
  colData   = meta,
  design    = ~ group
)
vsd_qc <- DESeq2::vst(dds, blind = TRUE)

saveRDS(dds,     "data/processed/dds_filtered.rds")
saveRDS(vsd_qc,  "data/processed/vsd_qc.rds")

# ---------------------------------------------------------------------------
# 4. Figures
# ---------------------------------------------------------------------------
## Fig 1 - library sizes ----------------------------------------------------
p1 <- ggplot(qc, aes(x = reorder(sample_id, lib_size), y = lib_size / 1e6,
                     fill = group)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = group_colours, name = "Group") +
  labs(title = "Library size per sample",
       subtitle = paste0("Range ", round(min(qc$lib_size) / 1e6, 1), "-",
                         round(max(qc$lib_size) / 1e6, 1),
                         " M counts; DESeq2 corrects for these differences via size factors"),
       x = NULL, y = "Total counts (millions)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
save_figure(p1, "Fig1_library_sizes", width = 9, height = 4.5)

## Fig 2 - expression distributions ----------------------------------------
# Subsampled to 5,000 genes for plotting speed only (the statistics below use
# all genes). Distributions shift after normalisation if library sizes differ.
set.seed(1)
plot_genes <- sample(rownames(log2cpm), min(5000, nrow(log2cpm)))
long <- data.frame(sample_id = colnames(log2cpm),
                   t(log2cpm[plot_genes, , drop = FALSE])) |>
  tidyr::pivot_longer(cols = -sample_id, names_to = "gene", values_to = "log2cpm") |>
  dplyr::left_join(meta[, c("sample_id", "group")], by = "sample_id")

p2 <- ggplot(long, aes(x = reorder(sample_id, log2cpm, FUN = median),
                       y = log2cpm, fill = group)) +
  geom_boxplot(outlier.size = 0.15, linewidth = 0.25) +
  scale_fill_manual(values = group_colours, name = "Group") +
  labs(title = "Expression distribution per sample (before normalisation)",
       subtitle = "log2(CPM + 1); 5,000 randomly chosen genes for display",
       x = NULL, y = "log2(CPM + 1)") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
save_figure(p2, "Fig2_expression_distributions", width = 9, height = 4.5)

## Fig 3 - PCA on the 500 most variable genes (VST) --------------------------
mat <- SummarizedExperiment::assay(vsd_qc)
rv  <- matrixStats::rowVars(mat)
sel <- order(rv, decreasing = TRUE)[seq_len(min(500, length(rv)))]
pca <- stats::prcomp(t(mat[sel, , drop = FALSE]))
pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pc_df <- data.frame(sample_id = rownames(pca$x),
                    PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                    stringsAsFactors = FALSE) |>
  dplyr::left_join(qc, by = "sample_id")

p3 <- ggplot(pc_df, aes(PC1, PC2, colour = group, shape = suffix)) +
  geom_point(size = 2.6, alpha = 0.9) +
  stat_ellipse(aes(group = group), type = "norm", level = 0.95,
               linetype = "dashed", linewidth = 0.4, show.legend = FALSE) +
  scale_colour_manual(values = group_colours, name = "Group") +
  scale_shape_manual(values = suffix_shapes, name = "Title suffix") +
  labs(title = "QC PCA (variance-stabilised counts, blind to group)",
       subtitle = paste0("Top 500 most variable genes; PC1 ",
                         round(pct[1], 1), "%, PC2 ", round(pct[2], 1), "%"),
       x = paste0("PC1 (", round(pct[1], 1), "%)"),
       y = paste0("PC2 (", round(pct[2], 1), "%)")) +
  theme_pub()
save_figure(p3, "Fig3_pca_qc", width = 7, height = 5.5)

## Fig 4 - sample-to-sample distance heatmap --------------------------------
sample_dists <- stats::dist(t(mat))
dist_mat <- as.matrix(sample_dists)
ann_col <- data.frame(Group = meta$group, Suffix = meta$suffix,
                      row.names = meta$sample_id)
ph <- pheatmap::pheatmap(
  dist_mat,
  annotation_col = ann_col,
  annotation_row = ann_col,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  col = grDevices::colorRampPalette(c("white", "#FDD49E", "#B2182B"))(100),
  fontsize = 7, border_col = NA,
  main = "Sample-to-sample distances (VST, Euclidean)",
  silent = TRUE
)
save_pheatmap(ph, "Fig4_sample_distance_heatmap", width = 9, height = 8)

# ---------------------------------------------------------------------------
# 5. Outlier diagnostics (descriptive, not automatic removal)
# ---------------------------------------------------------------------------
# Removing samples changes the biological question, so we REPORT candidates and
# justify any removal in the report - we never delete silently.
off_diag <- dist_mat
diag(off_diag) <- NA
median_dist <- apply(off_diag, 1, stats::median, na.rm = TRUE)
threshold   <- stats::median(median_dist) + 3 * stats::mad(median_dist)
qc$median_distance <- as.numeric(median_dist[qc$sample_id])
qc$outlier_flag    <- qc$median_distance > threshold

message("\nOutlier screen (median distance to all other samples):")
message("  threshold = median + 3*MAD = ", round(threshold, 1))
if (any(qc$outlier_flag)) {
  message("  flagged: ", paste(qc$sample_id[qc$outlier_flag], collapse = ", "))
  message("  -> inspect them in the report; removal needs a biological reason.")
} else {
  message("  no sample flagged; all samples are kept.")
}

# ---------------------------------------------------------------------------
# 6. Confounding diagnostics for the candidate technical covariate ----------
# ---------------------------------------------------------------------------
# We ask two questions:
#   (a) does the suffix separate samples on the PCA?      -> technical signal
#   (b) is the suffix nested inside group?                -> cannot be modelled
message("\nConfounding check: suffix x group")
ct <- table(meta$suffix, meta$group)
print(ct)
nested <- any(ct == 0)
message("  suffix is ", if (nested) "PARTLY NESTED in group" else "crossed with group",
        if (nested) " -> cannot be a covariate (not identifiable)" else "")

assoc <- do.call(rbind, lapply(c("PC1", "PC2", "PC3"), function(pc) {
  fit <- stats::lm(stats::reformulate(c("group", "suffix"), response = pc),
                   data = pc_df)
  a <- stats::anova(fit)
  data.frame(PC = pc, r_squared = round(summary(fit)$r.squared, 3),
             p_group = signif(a$`Pr(>F)`[1], 3),
             p_suffix = signif(a$`Pr(>F)`[2], 3))
}))
print(assoc, row.names = FALSE)

cor_libsize <- stats::cor(pc_df$PC1, log10(pc_df$lib_size))
message("  correlation PC1 vs log10(library size): ", round(cor_libsize, 3))

# ---------------------------------------------------------------------------
# 7. Save QC tables
# ---------------------------------------------------------------------------
utils::write.csv(qc[order(-qc$lib_size), ], "results/tables/qc_library_sizes.csv",
                 row.names = FALSE)
utils::write.csv(filter_summary, "results/tables/qc_filtering_summary.csv",
                 row.names = FALSE)
utils::write.csv(cbind(assoc, data.frame(cor_pc1_log10_libsize = round(cor_libsize, 3))),
                 "results/tables/qc_batch_proxy_check.csv", row.names = FALSE)

message("\nDone. Wrote dds_filtered.rds, vsd_qc.rds, 4 QC figures and 3 QC tables.")
message("Next: source(\"scripts/04_exploratory_analysis.R\")")
