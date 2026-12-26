# Interview preparation — questions you will actually be asked

Grouped by topic. The **bold line** is the answer to give; the indented text is
what to add if they push. Every answer is grounded in what this repository does,
so you can point at code.

---

## A. Dataset and design

**1. Why this dataset?**
Verified raw counts are deposited (not FPKM/TPM), ≥ 3 replicates per group, one
platform and one protocol, a strong interpretable contrast, a peer-reviewed result
to validate against, and small enough to run on a laptop.
> Add: I checked the GEO FTP folder of several candidate series first; most
> RNA-seq submissions contain only normalised values, which cannot be used with
> count-based models.

**2. How many replicates, and does it matter?**
10 healthy and 44 severe — both above the minimum, but unbalanced.
Replicates estimate biological variance; without them there is no dispersion and
therefore no test, only description.
> DESeq2 pools information across genes, which is what makes ~10 per group
> workable.

**3. What is the experimental unit?**
The patient/donor, not the read and not the gene.

**4. What would you change about the design?**
Age- and sex-matched controls, a disease control group (e.g. influenza or sepsis),
recorded batch/run, and a paired design if longitudinal sampling existed.

---

## B. Counts, normalisation, transformation

**5. Why raw counts and not FPKM/TPM?**
Count-based models need the mean–variance relationship of counts. FPKM/TPM divide
by library size and gene length: they destroy that relationship and their
uncertainty is not Poisson/NB, so p-values are not valid.
> Also: normalisation must be *inside* the model (as an offset), because the
> variance depends on the mean, which depends on the normalisation.

**6. What are size factors and how are they estimated?**
Sample-specific scaling factors from the median-of-ratios method: for each gene,
the ratio of a sample's count to its geometric mean across samples; the median of
those ratios is the size factor.
> Robust because it assumes most genes are *not* differentially expressed, and the
> median is not dragged by the few that are.

**7. Why is a log/ VST transformation used for PCA but counts are kept for DE?**
PCA and Euclidean distance assume roughly constant variance; raw counts violate
that badly (variance grows with mean), so the top PCs would just be the most
expressed genes. VST stabilises variance across the expression range.
> For DE we keep counts because the model *needs* the correct variance structure —
> transforming would throw it away.

**8. VST vs rlog vs log2(CPM+1)?**
VST and rlog are variance-stabilising and handle low counts; log2(CPM+1) is a
plain transform that still leaves mean-dependent variance at low counts and is
biased for low-abundance genes.
> VST is fast (and used here); rlog is slower but can be better for very small n.

**9. What does `blind = TRUE` mean and when did you use it?**
The transformation ignores the design. I used it for QC/unsupervised checks so
the PCA cannot be circular; `blind = FALSE` for figures where the design is known.

**10. The deposited matrix has non-integer values. Problem?**
No: they are estimated (expected) counts from an EM-based quantifier, which is the
same kind of input `tximport` supplies. It is documented rather than silently
rounded.
> Non-integer counts do not invalidate the NB model when they are expected counts;
> DESeq2 accepts them.

---

## C. Statistics

**11. What model does DESeq2 fit?**
Per gene, a negative-binomial GLM: log mean = intercept + group effect + log size
factor offset, with gene-wise dispersion estimated by empirical Bayes (shared
across genes).

**12. Why negative binomial and not Poisson?**
Biological replicates are more variable than Poisson allows (overdispersion).
NB adds a dispersion parameter: Var = μ + αμ².

**13. What is dispersion and why shrink it?**
The gene-specific variance parameter. With few replicates it is estimated noisily,
so DESeq2 fits a mean–dispersion trend and shrinks each gene towards it — this is
what buys power with small n.
> Shrinkage is towards a trend, not towards zero (the older DESeq2 approach).

**14. Wald or likelihood-ratio test?**
Wald here: tests one coefficient against zero. LRT is preferable when testing
several coefficients at once (e.g. a multi-level factor).

**15. What does `baseMean` mean?**
The mean of size-factor-normalised counts across samples — a measure of
expression level, used for filtering and for the MA plot.

**16. Why is `padj` sometimes `NA`?**
Three reasons: independent filtering (low-count genes removed), a gene with zero
counts everywhere, or a Cook's-distance outlier call.

**17. What is independent filtering?**
DESeq2 chooses a `baseMean` threshold that maximises discoveries at the chosen
alpha; genes below it get `padj = NA`. It is decided from expression level only —
*independent of the p-value* — so it does not bias the FDR.
> Filtering on p-values would; that is why the pre-filter in phase 3 also uses
> counts only.

---

## D. Multiple testing

**18. Why adjust p-values at all?**
Testing ~20,000 genes at α = 0.05 yields ~1,000 false positives by construction.

**19. FDR vs Bonferroni?**
Bonferroni controls the family-wise error rate (probability of *any* false
positive) and is far too conservative for genomics. Benjamini–Hochberg controls
the expected *proportion* of false positives among rejections — the right error
rate for a discovery list.

**20. What exactly does FDR < 0.05 mean?**
Among the genes called significant, ~5% are expected to be false positives. It is
a property of the list, not of any single gene.

**21. Is `padj = 0.049` "more significant" than `padj = 0.051`?**
No. The threshold is a decision rule, not a physical boundary. Report effect
sizes and effect-size confidence intervals alongside.

---

## E. Effect size, shrinkage, thresholds

**22. What does apeglm shrinkage do, and what does it *not* do?**
Re-estimates each log2 fold change with a prior centred at zero, so noisy
low-count estimates are pulled in.
> It does **not** change the p-values (those come from the unshrunken Wald test),
> and it does not create significance.

**23. Why require |log2FC| ≥ 1 as well as FDR?**
Statistical significance ≠ biological relevance: with large n, trivial changes are
significant. The effect-size threshold makes the list interpretable.
> I report the genes that pass FDR but fail the effect-size cut separately, rather
> than deleting them.

**24. Why is your top gene by p-value not necessarily the top gene by fold change?**
The p-value depends on expression level and dispersion as well as effect size.

---

## F. QC and diagnostics

**25. How do you detect outliers, and do you remove them?**
Median distance to other samples with a MAD-based threshold, Cook's distance from
the model, and inspection of the PCA. Removal is reported and justified — never
silent, because it changes the biological question.

**26. What would a "bad" dispersion plot look like?**
Gene estimates scattered far from the fitted trend, or a trend that does not
describe the cloud — the empirical-Bayes shrinkage would then be borrowing
information from the wrong places.

**27. How do you know the groups separate because of biology and not batch?**
I cannot prove it. I tested the only technical covariate available (a suffix in the
sample titles) and found/report whether it is identifiable; GEO provides no age,
sex or run information. This is stated as a limitation.

**28. What if a batch is perfectly confounded with condition?**
It is not identifiable — the design matrix is rank-deficient. You cannot "adjust"
for it; you can only report the confound, or collect new data.

---

## G. Interpretation and limitations

**29. Your up-regulated genes are neutrophil genes. What does that mean?**
Two possibilities that bulk data cannot separate: more neutrophils in the blood
(composition), or more transcription per neutrophil (regulation).
> To separate them: deconvolution (CIBERSORTx, MuSiC) or single-cell RNA-seq.

**30. How did you validate the pipeline?**
Positive control: independent recovery of CD177 and neutrophil granule genes
reported by the source study, in the same direction; plus blind PCA, dispersion
fit, and a sensitivity model.
> Also legitimate: permute the labels and confirm you get ~5% false positives at
> α = 0.05; or re-run on a second cohort.

**31. What can you *not* conclude?**
Causality, direction of effect (which came first), clinical utility, or that a
specific gene is a biomarker. The study is observational, single-cohort, and
composition-confounded.

---

## H. Enrichment

**32. ORA vs GSEA?**
ORA asks whether a predefined gene list (your thresholded hits) is over-represented
in a term; GSEA asks whether a term is shifted along the whole ranked list, using
every gene and no threshold.
> I ran both: agreement means the cut-off is not driving the result.

**33. What universe did you use, and why does it matter?**
The genes that entered the DE test after filtering. Using all ~20,000 annotated
genes inflates enrichment, because most of them were never testable here.

**34. Why `simplify()`?**
GO terms are hierarchically redundant: without collapsing (cut-off 0.7) one
biological idea appears 30 times and the dot plot is unreadable.

**35. What are the known biases of GO enrichment?**
Annotation bias towards well-studied genes and pathways, incomplete annotation,
and dependence on the chosen ontology and universe.

---

## I. Engineering and reproducibility

**36. How is this reproducible?**
Numbered scripts, one entry point (`run_all.R`), no manual edits to data, recorded
session info and package versions, a figure manifest, and data downloaded rather
than committed.

**37. How would you make it reproducible in two years?**
`renv::init()` + committing `renv.lock`, pinning Bioconductor release, and ideally
a container (Docker/Singularity) with the same R version.

**38. What would you do with 10× more samples or 10× more data?**
Same model; the bottlenecks move to I/O and memory — use `DESeq2` with
`BiocParallel`, consider `SummarizedExperiment` on-disk backends, and switch the
figures to incremental generation.

**39. What would you do differently next time?**
Decide the covariates before looking at the data, write the metadata parser with
tests, add an independent replication cohort from the start, and add deconvolution
so the composition question is answered rather than deferred.

**40. Where is the code that does X?**
Know your own repository: `02` parsing + metadata, `03` QC/filtering, `04` VST/PCA,
`05` DESeq2, `06` figures, `07` enrichment, `08` reproducibility record,
`R/utils.R` shared helpers.

---

## Red flags — things not to say

- ❌ "FPKM is fine for DESeq2." (It is not.)
- ❌ "padj < 0.05 proves the gene is biologically important."
- ❌ "The p-value is 0.001, so there is a 99.9% chance the gene is DE."
- ❌ "I removed the outliers because they looked bad." (Justify or report.)
- ❌ "The batch effect was corrected." (Only if you actually modelled it — here it
  was confounded and reported.)
- ❌ "I discovered a biomarker."
