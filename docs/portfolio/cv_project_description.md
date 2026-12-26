# CV / résumé entry

## Headline (one line, for a "Projects" or "Research experience" section)

**RNA-seq Differential Expression Analysis — reproducible DESeq2 pipeline on public
human whole-blood transcriptomes (n = 54) with GO enrichment and independent
validation against the source publication.**
*R · Bioconductor · DESeq2 · clusterProfiler · R Markdown · Git — [github.com/nourbenchaaben](https://github.com/nourbenchaaben/RNA-seq-Differential-Expression-Analysis)*

---

## Version A — two lines (tight CV)

> **RNA-seq Differential Expression Analysis** — individual project, R/Bioconductor.
> Built an end-to-end, reproducible pipeline (QC → DESeq2 → FDR control → GO
> enrichment → R Markdown report) on a public whole-blood COVID-19 dataset
> (GEO GSE171110, 54 samples); validated the pipeline by independently recovering
> the neutrophil-activation signature reported in the original publication.

## Version B — five bullets (research CV, internships)

> **RNA-seq Differential Expression Analysis** — independent bioinformatics project
> **Stack:** R, Bioconductor, DESeq2, apeglm, ggplot2, pheatmap, EnhancedVolcano,
> clusterProfiler, R Markdown, Git/GitHub
>
> - Selected and **verified** a public dataset by inspecting the GEO supplementary
>   files, rejecting several candidate studies that deposited only FPKM/TPM and
>   therefore cannot support count-based models (GEO GSE171110; 44 severe COVID-19
>   vs 10 healthy donors).
> - Wrote a **9-script, re-runnable pipeline** (one command: `run_all.R`) covering
>   parsing of a non-standard count file, quality control, count-based filtering,
>   variance-stabilising transformation, PCA/clustering, differential expression,
>   figures and enrichment — with no manual steps.
> - Modelled counts with a **negative-binomial GLM** (DESeq2) using empirical-Bayes
>   dispersion and Benjamini–Hochberg FDR control; applied **apeglm** shrinkage so
>   that fold-change ranking is not driven by low-count noise.
> - Produced **publication-quality figures** (volcano, MA, PCA, correlation
>   heatmap, top-gene heatmap; 300 dpi PNG + vector PDF) and a knitted scientific
>   report with methods, results, limitations and references.
> - **Validated against the literature**: the pipeline independently recovers CD177
>   and neutrophil granule genes as up-regulated, matching the original study —
>   reported as a positive control rather than as a discovery.
> - Documented reproducibility (recorded session info, package version table,
>   figure manifest) and stated the study's limitations, notably that bulk blood
>   data cannot separate cell-composition shifts from transcriptional regulation.

---

## Skills line (copy into the "Technical skills" section)

`R` · `RStudio` · `Bioconductor` · `DESeq2` · `statistical modelling (negative
binomial GLM)` · `multiple-testing correction (FDR/BH)` · `PCA` ·
`hierarchical clustering` · `ggplot2` · `pheatmap` · `EnhancedVolcano` ·
`clusterProfiler` · `GO enrichment` · `R Markdown` · `reproducible research` ·
`Git/GitHub` · `scientific writing`

---

## Numbers to insert after running the pipeline

Fill these from the named files, then delete this section. Never type a number
you have not seen in your own output.

| Statement | Value | Source file |
|---|---|---|
| Genes tested after filtering | `[…]` | `results/tables/key_results.md` |
| DE genes at FDR < 0.05 (any effect size) | `[…]` | same |
| Up-regulated (FDR < 0.05, log2FC ≥ 1) | `[…]` | same |
| Down-regulated (FDR < 0.05, log2FC ≤ −1) | `[…]` | same |
| Top enriched GO BP term (up genes) | `[…]` | `results/tables/GO_BP_ORA_up.csv` (first row) |
| Top enriched GO BP term (down genes) | `[…]` | `results/tables/GO_BP_ORA_down.csv` |
| Publication-reported genes recovered as up | `[…] / […]` | `results/tables/positive_control_genes.csv` |

Suggested phrasing once filled:

> "Identified **[n]** differentially expressed genes at FDR < 0.05
> (**[n]** up, **[n]** down at |log2FC| ≥ 1), enriched for **[top GO term]** and
> **[second GO term]**; independently recovered **[n]** of the **[n]**
> neutrophil-activation genes reported by the original study."

---

## What not to write

- ❌ "Discovered novel biomarkers" — this is a re-analysis; discoveries belong to
  the original study.
- ❌ "Proved that X causes Y" — bulk observational data cannot support causal
  claims.
- ❌ "Used machine learning / AI" — unless you actually added a model and can
  defend it.
- ❌ Any number you have not generated yourself.
