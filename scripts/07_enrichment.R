#!/usr/bin/env Rscript
# =============================================================================
# scripts/07_enrichment.R    PHASE 7 - BIOLOGICAL INTERPRETATION
# -----------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES
#   1. Annotates the top genes (symbol -> Entrez, full gene name).
#   2. Gene Ontology Biological Process OVER-REPRESENTATION analysis (ORA),
#      separately for up- and down-regulated genes, with the correct universe.
#   3. Optional GSEA on the full ranked list (no threshold needed).
#   4. Independent positive-control check against the source publication.
#
# WHY ORA AND GSEA ARE DIFFERENT (do not mix them up)
#   ORA/enrichGO: "given my cut-off list, which GO terms are over-represented?"
#     Fast and intuitive, but ignores effect size and the genes that just missed
#     the cut-off, and it is sensitive to the arbitrary threshold.
#   GSEA/gseGO: "is a GO term shifted towards the top of the whole ranked list?"
#     Uses every gene, no threshold - but slower and harder to explain.
#   Reporting both is standard practice; agreement between them is reassuring.
#
# THE UNIVERSE
#   The universe must be the genes that could have been found - i.e. the genes
#   that entered the DE test after low-count filtering. Using all 20,000 symbols
#   in the genome inflates enrichment. This is a classic review-killer.
#
# INPUT   results/tables/DE_full.csv, data/processed/vsd.rds
# OUTPUT  results/tables/top50_DE_annotated.csv
#         results/tables/GO_BP_ORA_up.csv, GO_BP_ORA_down.csv
#         results/tables/GO_BP_GSEA.csv
#         results/tables/positive_control_genes.csv
#         figures/Fig12_go_bp_up.{png,pdf}, Fig13_go_bp_down, Fig14_gsea_go_bp,
#                 Fig15_positive_control_genes
#
# RUN     source("scripts/07_enrichment.R")
# =============================================================================

source("R/utils.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

padj_cut <- 0.05
lfc_cut  <- 1

de  <- load_de_table()
vsd <- readRDS("data/processed/vsd.rds")

message("== Phase 7: interpretation ==")

## ---- 1. Annotation of top genes -------------------------------------------
top_up   <- utils::head(de$gene[de$regulation == "up"], 50)
top_down <- utils::head(de$gene[de$regulation == "down"], 50)
top_all  <- unique(c(top_up, top_down))

anno <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db, keys = top_all, keytype = "SYMBOL",
                        columns = c("ENTREZID", "GENENAME"))
)
anno <- anno[!duplicated(anno$SYMBOL), ]

de_top <- de[de$gene %in% top_all, ]
de_top <- dplyr::left_join(de_top, anno, by = c("gene" = "SYMBOL"))
de_top <- de_top[order(de_top$regulation, de_top$padj), ]
utils::write.csv(de_top, "results/tables/top50_DE_annotated.csv", row.names = FALSE)

message("\nTop 10 up-regulated genes with annotation:")
print(utils::head(de_top[de_top$regulation == "up",
                         c("gene", "log2FoldChange", "padj", "GENENAME")], 10),
      row.names = FALSE)

## ---- 2. Symbol -> Entrez mapping and the universe -------------------------
all_symbols <- de$gene
map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db, keys = unique(all_symbols),
                        keytype = "SYMBOL", columns = "ENTREZID")
)
map <- map[!is.na(map$ENTREZID) & !duplicated(map$SYMBOL), ]
universe_entrez <- unique(map$ENTREZID)
message("\nMapped ", fmt_int(nrow(map)), " of ", fmt_int(length(all_symbols)),
        " symbols to Entrez IDs (", round(100 * nrow(map) / length(all_symbols), 1),
        "%); universe = ", fmt_int(length(universe_entrez)), " genes")

entrez_for <- function(symbols) {
  unique(map$ENTREZID[map$SYMBOL %in% symbols])
}
up_entrez   <- entrez_for(de$gene[de$regulation == "up"])
down_entrez <- entrez_for(de$gene[de$regulation == "down"])
message("  up genes with Entrez ID  : ", length(up_entrez))
message("  down genes with Entrez ID: ", length(down_entrez))

## ---- 3. GO Biological Process over-representation -------------------------
run_ora <- function(genes, label) {
  if (length(genes) < 10) {
    message("  ", label, ": fewer than 10 genes, ORA skipped.")
    return(NULL)
  }
  ego <- clusterProfiler::enrichGO(
    gene          = genes,
    universe      = universe_entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    minGSSize     = 10,
    maxGSSize     = 500,
    readable      = FALSE
  )
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    message("  ", label, ": no enriched terms at FDR < 0.05.")
    return(NULL)
  }
  # simplify() removes redundant parents/children so that one biological idea
  # is not reported 30 times. Then we translate Entrez IDs back to symbols.
  ego_s <- tryCatch(
    clusterProfiler::simplify(ego, cutoff = 0.7, by = "p.adjust",
                              select_fun = min),
    error = function(e) {
      message("  simplify() failed (", conditionMessage(e),
              "); keeping the unsimplified result.")
      ego
    }
  )
  ego_s <- clusterProfiler::setReadable(ego_s, OrgDb = org.Hs.eg.db,
                                        keyType = "ENTREZID")
  ego_s
}

message("\nGO BP over-representation (up-regulated genes) ...")
ego_up <- run_ora(up_entrez, "up")
if (!is.null(ego_up)) {
  tbl <- as.data.frame(ego_up)
  utils::write.csv(tbl, "results/tables/GO_BP_ORA_up.csv", row.names = FALSE)
  message("  ", nrow(tbl), " terms; top: ", tbl$Description[1])
  p <- enrichplot::dotplot(ego_up, showCategory = 20) +
    labs(title = "GO Biological Process - up-regulated in severe COVID-19",
         subtitle = "Over-representation, FDR < 0.05, terms simplified",
         x = "Gene ratio") +
    theme_pub()
  save_figure(p, "Fig12_go_bp_up", width = 9, height = 6.5)
}

message("\nGO BP over-representation (down-regulated genes) ...")
ego_down <- run_ora(down_entrez, "down")
if (!is.null(ego_down)) {
  tbl <- as.data.frame(ego_down)
  utils::write.csv(tbl, "results/tables/GO_BP_ORA_down.csv", row.names = FALSE)
  message("  ", nrow(tbl), " terms; top: ", tbl$Description[1])
  p <- enrichplot::dotplot(ego_down, showCategory = 20) +
    labs(title = "GO Biological Process - down-regulated in severe COVID-19",
         subtitle = "Over-representation, FDR < 0.05, terms simplified",
         x = "Gene ratio") +
    theme_pub()
  save_figure(p, "Fig13_go_bp_down", width = 9, height = 6.5)
}

## ---- 4. GSEA on the full ranked list (threshold-free) ---------------------
# A supplementary, threshold-free view. If ORA and GSEA disagree, the cut-off
# is doing the work, not the biology - and that is worth reporting.
message("\nGSEA on the full ranked list (GO BP) ...")
gse <- NULL
ranked <- de$log2FoldChange
names(ranked) <- de$gene
ranked <- sort(ranked[!is.na(ranked) & !duplicated(names(ranked))], decreasing = TRUE)
ranked <- ranked[is.finite(ranked)]

if (length(ranked) >= 500) {
  gse <- tryCatch(
    clusterProfiler::gseGO(
      geneList     = ranked,
      OrgDb        = org.Hs.eg.db,
      keyType      = "SYMBOL",
      ont          = "BP",
      minGSSize    = 15,
      maxGSSize    = 500,
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      verbose      = FALSE
    ),
    error = function(e) {
      message("  gseGO failed (", conditionMessage(e), "); GSEA skipped.")
      NULL
    }
  )
}
if (!is.null(gse) && nrow(as.data.frame(gse)) > 0) {
  gse_tbl <- as.data.frame(gse)
  utils::write.csv(gse_tbl, "results/tables/GO_BP_GSEA.csv", row.names = FALSE)
  message("  ", nrow(gse_tbl), " enriched terms; top activated: ",
          gse_tbl$Description[which.max(gse_tbl$NES)])
  p <- enrichplot::dotplot(gse, showCategory = 10, split = ".sign") +
    facet_grid(. ~ .sign) +
    labs(title = "GSEA - GO Biological Process",
         subtitle = "Whole ranked list, no fold-change threshold",
         x = "Gene ratio") +
    theme_pub()
  save_figure(p, "Fig14_gsea_go_bp", width = 10, height = 6)
} else {
  message("  no GSEA result at FDR < 0.05 (or GSEA unavailable).")
}

## ---- 5. Positive-control check against the source publication -------------
# The paper reports neutrophil activation (CD177) as a hallmark of severity.
# If an independent pipeline cannot recover these genes, the pipeline is wrong.
control_genes <- c("CD177", "LTF", "BPI", "LCN2", "CEACAM8", "DEFA4", "MMP9",
                   "S100A8", "S100A9", "CXCL8", "IFI27", "ISG15", "ELANE", "PRTN3")

ctrl <- de[de$gene %in% control_genes,
           c("gene", "baseMean", "log2FoldChange", "padj", "regulation")]
ctrl <- ctrl[order(-ctrl$log2FoldChange), ]
ctrl$reported_in_publication <- ctrl$gene %in% c("CD177", "LTF", "BPI", "LCN2",
                                                 "CEACAM8", "DEFA4")
utils::write.csv(ctrl, "results/tables/positive_control_genes.csv", row.names = FALSE)

message("\nPositive controls (publication reported neutrophil/CD177 up-regulation):")
print(ctrl, row.names = FALSE)

n_recovered <- sum(ctrl$regulation == "up" & ctrl$reported_in_publication)
n_expected  <- sum(ctrl$reported_in_publication)
message("\n  recovered as significantly up-regulated: ", n_recovered, " / ",
        n_expected, " publication-reported genes")
if (n_expected > 0 && n_recovered >= 0.5 * n_expected) {
  message("  -> direction and significance agree with the source study ",
          "(an independent confirmation of the pipeline).")
} else {
  message("  -> MISMATCH: investigate before interpreting anything else. ",
          "Check group labels, the contrast direction and the reference level.")
}

# Figure: raw VST expression of the genes the publication highlighted.
ctrl_plot_genes <- control_genes[control_genes %in% rownames(SummarizedExperiment::assay(vsd))]
ctrl_plot_genes <- utils::head(ctrl_plot_genes, 12)
if (length(ctrl_plot_genes) >= 4) {
  mat <- SummarizedExperiment::assay(vsd)[ctrl_plot_genes, , drop = FALSE]
  long <- data.frame(sample_id = colnames(mat), t(mat), check.names = FALSE) |>
    tidyr::pivot_longer(cols = -sample_id, names_to = "gene", values_to = "vst") |>
    dplyr::mutate(gene = factor(gene, levels = ctrl_plot_genes))

  grp <- load_metadata()[, c("sample_id", "group")]
  long <- dplyr::left_join(long, grp, by = "sample_id")

  p <- ggplot(long, aes(x = group, y = vst, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.45, colour = "grey20") +
    facet_wrap(~ gene, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = group_colours, guide = "none") +
    labs(title = "Neutrophil-activation genes reported by the source study",
         subtitle = "Variance-stabilised expression; each point is one sample",
         x = NULL, y = "VST expression",
         caption = "Positive control: independent confirmation of the published result") +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  save_figure(p, "Fig15_positive_control_genes", width = 10, height = 6)
}

message("\nDone. Tables + figures written.")
message("Next: source(\"scripts/08_summary.R\")")
