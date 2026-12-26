# LinkedIn announcement

**Publish only after running the pipeline and filling the `[…]` values.**
Attach 2–3 figures (`Fig8_volcano`, `Fig10_heatmap_top50` or `Fig5_pca_vst`) and
link the GitHub repository.

---

## Long version (~200 words)

> **From raw counts to biology: my first full RNA-seq differential expression project**
>
> I just finished an end-to-end RNA-seq analysis — not a tutorial copy, but a
> pipeline I designed, debugged and validated.
>
> **Question:** what changes in the blood transcriptome of patients with severe
> COVID-19?
> **Data:** public whole-blood RNA-seq from NCBI GEO (GSE171110) — 44 severe
> patients and 10 healthy donors. Finding it was the first lesson: most GEO
> RNA-seq studies deposit only FPKM/TPM, which cannot be used with count-based
> models. I checked the deposited files of several candidate datasets before
> committing to one.
>
> **What I built (in R/Bioconductor):**
> • a 9-script reproducible pipeline, one command to run it all
> • quality control, count-based filtering, variance-stabilising transformation
> • PCA and clustering to check the data before any p-value
> • DESeq2 (negative-binomial GLM), Benjamini–Hochberg FDR, apeglm shrinkage
> • publication-quality figures and a knitted scientific report
> • GO enrichment to move from gene lists to processes
>
> **Result:** [n] genes differentially expressed at FDR < 0.05 ([n] up, [n] down),
> enriched for [top GO term]. As a positive control, the pipeline independently
> recovered CD177 and the neutrophil-activation genes reported by the original
> study — if it hadn't, my code would have been wrong, not the biology.
>
> **What I learned most:** the hard parts are the decisions, not the syntax —
> why raw counts and not FPKM, why FDR and not raw p-values, why shrinkage, and
> why bulk blood data cannot tell you whether a change is regulation or a change
> in cell composition. I wrote those limits into the report instead of hiding them.
>
> Code, figures and report: [link]
>
> #Bioinformatics #RNAseq #RStats #Bioconductor #DESeq2 #Transcriptomics #DataScience #OpenScience

---

## Short version (~80 words)

> Finished my first end-to-end RNA-seq differential expression project in
> R/Bioconductor: public whole-blood COVID-19 data (GEO GSE171110, 54 samples) →
> QC → DESeq2 with FDR control → GO enrichment → publication figures → knitted
> report, all reproducible from one command.
>
> [n] genes differentially expressed at FDR < 0.05, enriched for [top GO term].
> Best sanity check: the pipeline independently recovers the CD177 /
> neutrophil-activation signature from the original publication.
>
> Code and figures: [link]
> #Bioinformatics #RNAseq #RStats #DESeq2 #Transcriptomics

---

## Post checklist

- [ ] Pipeline run end-to-end, `run_all.R` finishes without error
- [ ] `[…]` replaced with values from `results/tables/key_results.md`
- [ ] Report knitted (`report/analysis_report.html` opens correctly)
- [ ] Figures attached, at least one readable on a phone screen
- [ ] Repository link works in an incognito window
- [ ] No over-claiming: "re-analysis", not "discovery"; association, not causation
- [ ] Tag the tools' communities only if you actually used them (no spam tagging)
- [ ] Consider a 60–90 s screen recording of `run_all.R` running — it shows the
      work behind the figures

## Replying to comments

| Comment | Answer |
|---|---|
| "Why not just use GEO2R?" | GEO2R runs limma on processed values; it cannot use these raw counts and gives no control over filtering, shrinkage or the model. |
| "Why only 10 controls?" | That is what the deposited cohort provides; DESeq2 shares dispersion across genes, but I state the power asymmetry as a limitation. |
| "How do you know your code is right?" | Positive control: independent recovery of the published CD177/neutrophil signature, plus QC checks (blind PCA, dispersion fit) and a second model including the only technical covariate available. |
| "What would you do next?" | Replicate in an independent blood cohort, add cell-type deconvolution to separate composition from regulation, and add covariates (age, sex) that GEO does not provide. |
