#!/usr/bin/env Rscript
# =============================================================================
# tests/test_de_pipeline.R - end-to-end test of the statistics on SIMULATED data
# -----------------------------------------------------------------------------
# Why simulate? Because a real analysis can be "wrong" in ways you cannot see:
# the volcano plot looks lovely either way. Here we KNOW the truth, so we can
# assert that the code finds it.
#
# The simulation plants:
#   * 120 up-regulated genes  (log2FC = +2)
#   * 120 down-regulated genes (log2FC = -2)
#   * 2,760 null genes
#   * unequal library sizes, negative-binomial noise, gene-wise dispersion
#
# We then run the exact machinery used by scripts/03 and 05 (filter -> DESeq2 ->
# results) and check four things:
#   1. sensitivity      - most planted genes are recovered
#   2. FDR control      - few null genes are called significant
#   3. direction        - recovered genes point the right way
#   4. normalisation    - size factors track the simulated library sizes
#
# RUN   source("tests/run_tests.R")    or    Rscript tests/test_de_pipeline.R
# =============================================================================

if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("DESeq2 missing. Run: source(\"scripts/00_install_packages.R\")",
       call. = FALSE)
}
source("R/utils.R")
source("tests/helpers.R")
suppressPackageStartupMessages(library(DESeq2))

simulate_counts <- function(n_genes = 3000, n_per_group = 8,
                            n_up = 120, n_down = 120,
                            gene_disp = 0.08, seed = 42) {
  set.seed(seed)

  base_mu <- stats::rnbinom(n_genes, mu = 250, size = 3) + 5
  truth   <- rep("null", n_genes)
  lfc     <- rep(0, n_genes)
  lfc[seq_len(n_up)] <- 2
  truth[seq_len(n_up)] <- "up"
  lfc[n_up + seq_len(n_down)] <- -2
  truth[n_up + seq_len(n_down)] <- "down"

  group <- factor(rep(c("healthy", "severe_covid"), each = n_per_group),
                  levels = c("healthy", "severe_covid"))
  lib_factor <- stats::runif(length(group), 0.6, 1.6)

  counts <- matrix(0, nrow = n_genes, ncol = length(group))
  for (j in seq_along(group)) {
    effect <- if (as.character(group[j]) == "severe_covid") 2^lfc else 1
    counts[, j] <- stats::rnbinom(n_genes, mu = base_mu * effect * lib_factor[j],
                                  size = 1 / gene_disp)
  }
  rownames(counts) <- sprintf("GENE%04d", seq_len(n_genes))
  colnames(counts) <- sprintf("S%02d", seq_along(group))

  meta <- data.frame(sample_id = colnames(counts), group = group,
                     row.names = colnames(counts))
  list(counts = counts, meta = meta, truth = truth, lfc = lfc,
       lib_factor = lib_factor)
}

run_checks <- function() {
  res <- list()
  sim <- simulate_counts()

  # --- filtering (same rule as scripts/03_qc_filtering.R) -------------------
  keep <- filter_low_counts(sim$counts, min_count = 10,
                            min_samples = min(table(sim$meta$group)))
  res[[length(res) + 1]] <- check(
    sum(keep) >= 0.8 * nrow(sim$counts),
    "filter: keeps most simulated genes",
    info = paste(sum(keep), "of", nrow(sim$counts), "kept"))
  res[[length(res) + 1]] <- check(
    !any(keep == FALSE & sim$truth != "null" & rowMeans(sim$counts) < 10),
    "filter: never the reason a high-expression gene is lost")

  # --- model (same calls as scripts/05_differential_expression.R) -----------
  dds <- DESeqDataSetFromMatrix(sim$counts[keep, , drop = FALSE],
                               colData = sim$meta, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  res_obj <- results(dds, contrast = c("group", "severe_covid", "healthy"),
                     alpha = 0.05)

  sf <- sizeFactors(dds)
  res[[length(res) + 1]] <- check(
    stats::cor(sf, sim$lib_factor) > 0.9,
    "normalisation: size factors track simulated library sizes",
    info = paste("r =", round(stats::cor(sf, sim$lib_factor), 3)))

  truth <- sim$truth[keep]
  padj  <- res_obj$padj
  lfc   <- res_obj$log2FoldChange

  is_up   <- truth == "up"   & !is.na(padj) & padj < 0.05 & lfc > 0
  is_down <- truth == "down" & !is.na(padj) & padj < 0.05 & lfc < 0

  res[[length(res) + 1]] <- check(
    mean(is_up) >= 0.8,
    "sensitivity: >= 80% of planted up genes recovered",
    info = paste0(round(100 * mean(is_up), 1), "%"))

  res[[length(res) + 1]] <- check(
    mean(is_down) >= 0.8,
    "sensitivity: >= 80% of planted down genes recovered",
    info = paste0(round(100 * mean(is_down), 1), "%"))

  # FDR control: the proportion of NULL genes called significant must stay near
  # the nominal 5%. We allow 10% to avoid flaky failures on unlucky seeds.
  null_called <- mean(truth == "null" & !is.na(padj) & padj < 0.05)
  res[[length(res) + 1]] <- check(
    null_called <= 0.10,
    "FDR: false-positive rate among null genes stays controlled",
    info = paste0(round(100 * null_called, 2), "% of null genes"))

  # Direction: no significant call should point the wrong way.
  wrong_way <- sum(truth == "up" & !is.na(padj) & padj < 0.05 & lfc < 0) +
               sum(truth == "down" & !is.na(padj) & padj < 0.05 & lfc > 0)
  res[[length(res) + 1]] <- check(
    wrong_way == 0,
    "sign: no gene called significant in the wrong direction",
    info = paste(wrong_way, "wrong-way calls"))

  # Shrinkage must not invent signal, and must keep the ranking sensible.
  shrunk <- lfcShrink(dds, coef = grep("^group_", resultsNames(dds), value = TRUE),
                      type = "apeglm", quiet = TRUE)
  res[[length(res) + 1]] <- check(
    stats::cor(shrunk$log2FoldChange, sim$lfc[keep], method = "spearman") > 0.7,
    "shrinkage: shrunken log2FC still ranks genes like the truth",
    info = paste("rho =",
                 round(stats::cor(shrunk$log2FoldChange, sim$lfc[keep],
                                  method = "spearman"), 3)))

  # The planted genes must come out on top of the list.
  top100 <- rownames(res_obj)[order(res_obj$padj)][1:100]
  res[[length(res) + 1]] <- check(
    mean(sim$truth[match(top100, rownames(sim$counts))] != "null") >= 0.9,
    "ranking: >= 90% of the top-100 by padj are true positives",
    info = paste0(round(100 * mean(sim$truth[match(top100, rownames(sim$counts))] != "null"), 1),
                  "%"))

  do.call(rbind, res)
}

if (sys.nframe() == 0) report(run_checks())
