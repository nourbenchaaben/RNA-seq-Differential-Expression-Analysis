# Dataset selection and justification

**Project:** RNA-seq Differential Expression Analysis
**Phase:** 1 (dataset selection — completed)
**Date of verification:** 2026-12-25
**Analyst:** nourbenchaaben

---

## 1. Selection criteria

A dataset was accepted only if **all** of the following held:

| # | Criterion | Why it matters |
|---|---|---|
| C1 | Human, disease-related contrast between exactly two conditions | Matches the project objective; interpretable biology |
| C2 | **At least 3 biological replicates per condition** | Replicates are what make variance estimable; without them there is no statistics, only description |
| C3 | **Raw (un-normalised) counts publicly deposited** | DESeq2 models count noise; FPKM/TPM/CPM break the negative-binomial model |
| C4 | One accession, one count matrix covering *all* samples | Avoids stitching files, batch artefacts from mixed pipelines |
| C5 | Peer-reviewed publication linked to the accession | Lets us compare our results to an independent analysis |
| C6 | ≤ ~100 samples, ≤ ~60k genes | Runs in minutes on a laptop; keeps the focus on statistics, not compute |
| C7 | Sample-level metadata available | Required to build `colData` correctly |

---

## 2. Screening log (what was checked, and what was rejected)

Each candidate was checked against the **actual file listing of the GEO FTP
supplementary folder**, not against a blog or tutorial. This step is the single
most common source of error in student projects.

| Accession | Contrast | Files actually deposited | Verdict |
|---|---|---|---|
| GSE50760 | Colorectal cancer: 18 normal colon / 18 primary tumour / 18 liver metastasis (paired) | `GSE50760_RAW.tar` containing **per-sample `*_FPKM.txt.gz` only** | ❌ Rejected — no raw counts; would require re-quantifying 54 SRA runs from FASTQ |
| GSE142279 | Colorectal cancer: 20 tumour / 20 matched normal | `GSE142279_FPKM.xls.gz` | ❌ Rejected — FPKM only |
| GSE52778 | Human airway smooth muscle, dexamethasone vs untreated (8 samples) | `GSE52778_All_Sample_FPKM_Matrix.txt.gz`, DE table | ❌ Rejected as *primary* — FPKM only on GEO (counts exist only through the Bioconductor `airway` package); also only 8 samples. Kept as a fallback for pipeline debugging |
| GSE150910 | Idiopathic pulmonary fibrosis vs control lung | `GSE150910_gene-level_count_file.csv.gz` (7.7 MB) + 129 MB kallisto summary | ✅ Valid counts — kept as **backup option** (large, IPF, no paired design) |
| GSE152418 | COVID-19 vs healthy PBMC | `GSE152418_p20047_Study1_RawCounts.txt.gz` (1.6 MB) | ✅ Valid counts — kept as **backup option** (17 vs 17, balanced, smaller) |
| **GSE171110** | **Severe COVID-19 vs healthy donor, whole blood** | **`GSE171110_Data_RNAseq_raw_counts_geo.txt.gz` (4.4 MB)** + norm counts + series matrix | ✅ **SELECTED** |

> Lesson worth internalising: "RNA-seq" on GEO does **not** imply that counts are
> available. Always open the supplementary folder and read the file names before
> committing to a dataset.

---

## 3. Selected dataset — verified facts

| Field | Value (as verified at source) |
|---|---|
| **Accession** | **GSE171110** |
| Title | "Whole blood transciptome analysis in severe Covid-19 patients and healthy donors" *(submitter's spelling preserved)* |
| Repository | NCBI Gene Expression Omnibus (GEO) |
| Organism | *Homo sapiens* (taxid 9606) |
| Experiment type | Expression profiling by high-throughput sequencing |
| Platform | **GPL16791 — Illumina HiSeq 2500** (one platform only → no cross-platform batch effect) |
| Samples | **54 total: 44 severe COVID-19 + 10 healthy donors** |
| Tissue / molecule | Whole blood, total RNA |
| Library prep | Tempus™ Spin RNA Isolation Kit (Invitrogen) + **GLOBINclear™** globin mRNA depletion |
| Submitted / public | 2021-03-29 / **2021-05-27** |
| Series matrix | `GSE171110_series_matrix.txt.gz` |
| Raw counts | `GSE171110_Data_RNAseq_raw_counts_geo.txt.gz` (4.4 MB) |
| Normalized counts | `GSE171110_Data_RNAseq_norm_counts_geo.txt.gz` (8.1 MB) — **deliberately not used** |
| BioProject | PRJNA718349 |
| SRA study | SRP312643 |
| GEO landing page | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171110 |

### Associated publication

> Lévy Y, Wiedemann A, Hejblum BP, Durand M, Lefebvre C, Surénaud M, Perreau M,
> Foucat E, Déchenaud M, Tisserand P, Blengio F, Hivert B, Gauthier M,
> Cervantes-Gonzalez M, Bachelet D, Laouénan C, Bouadma L, Timsit J-F,
> Yazdanpanah Y, Pantaleo G, Hocini H, Thiébaut R; French COVID cohort study group.
> **CD177, a specific marker of neutrophil activation, is associated with
> coronavirus disease 2019 severity and death.**
> *iScience*. 2021;24(7):102711.
> PMID: **34127958** · PMCID: **PMC8189740** · DOI: **10.1016/j.isci.2021.102711**
> Erratum: *iScience*. 26(1):105715 (PMID 36590178).

Our work is a **re-analysis** of the deposited data. We do not re-analyse the
paper's exact statistic (it used a supervised/unsupervised neutrophil-focused
approach); we run a standard bulk DE + enrichment workflow and then check whether
our top genes agree with the paper's central claim.

---

## 4. Experimental metadata (what GEO actually provides)

GEO gives us essentially one biological covariate, plus identifiers:

- `!Sample_characteristics_ch1` = `status: Healthy` **or** `status: Severe Covid-19`
  → 10 vs 44.
- `!Sample_title` = e.g. `507-V Healthy`, `1-C Severe Covid-19`, `56 Severe Covid-19`.
- `!Sample_geo_accession` = GSM5218990 … GSM5219043.
- The count file additionally carries, **per column**, a `Sample_ID` and a
  `Code_Patient` row (e.g. `001-WEZH D1`, `002-0001`, `051-0001`, `507-V`).

The metadata table we will build in Phase 2 therefore has these columns:

| Column | Definition | Role |
|---|---|---|
| `sample_id` | column name in the count matrix (e.g. `507-V`) | joins counts to metadata |
| `gsm` | GEO accession (e.g. `GSM5218990`) | traceability |
| `group` | `healthy` / `severe_covid` | **primary factor** |
| `title_suffix` | `V`, `C`, or `none` parsed from the title | *candidate* technical covariate — diagnostic only |
| `code_patient` | de-identified patient code from the count file | patient identity, traceability |

**Known gap:** GEO does **not** provide age, sex, comorbidity, sampling date,
sequencing run, or treatment here. This is a real limitation of the dataset and
will be stated explicitly in the report rather than papered over.

---

## 5. Why this dataset is suitable

1. **C2 — replicates:** 10 healthy and 44 severe patients. Both groups are well
   above the minimum of 3; the smaller group (10) still supports dispersion
   estimation because DESeq2 shares information across genes.
2. **C3 — raw counts:** an explicit `raw_counts` file is deposited. We never touch
   the `norm_counts` file, because pre-normalised input invalidates DESeq2's
   variance model.
3. **C1 — clear, biologically meaningful contrast:** severe COVID-19 vs healthy in
   whole blood. The expected signal is strong and *interpretable* (neutrophil
   activation, interferon response, loss of T/B-cell signatures), so the pipeline
   can be validated against known biology instead of trusting a p-value.
4. **Built-in positive control:** the source publication reports **CD177** (and
   neutrophil genes such as *LTF*, *BPI*, *LCN2*, *CEACAM8*, *DEFA4*) as
   up-regulated in severe disease. If our independent DESeq2 run does not
   reproduce that direction, something in *our* pipeline is wrong. This is a
   powerful, honest way to demonstrate correctness in a portfolio README.
5. **C6 — tractable:** 54 samples × ~20k genes. `DESeq()` takes seconds to a few
   minutes on a normal laptop; no cluster needed.
6. **One platform (GPL16791), one protocol** → fewer technical confounders than a
   merged multi-study dataset.
7. **Widely reused in the literature**, so our enrichment results can be compared
   with independent publications (e.g. neutrophil degranulation, immunoglobulin
   production, cell-cycle terms).

### Biological background (the "why" behind the numbers)

- COVID-19 severity is driven substantially by a **dysregulated innate immune
  response**: emergency myelopoiesis, neutrophil activation/degranulation, and
  release of immature granulocytes into circulation.
- Whole blood is a mixture of cell types. In severe disease, the **composition**
  shifts (neutrophilia, lymphopenia), so an mRNA difference can reflect
  *more cells of a type*, *more transcript per cell*, or both.
- **Globin depletion** was performed, otherwise haemoglobin transcripts (HBB,
  HBA1/2, ALAS2) would dominate ~50 % of reads and destroy sensitivity.
- Consequence for interpretation: many "up-regulated" genes will be
  **neutrophil/granulocyte genes**, and many "down-regulated" genes will be
  **T-cell / B-cell / ribosomal genes**. That is real biology, but it is
  *cell-composition* biology — a limitation we must state (bulk RNA-seq cannot
  separate composition from regulation).

---

## 6. Design cautions we will treat explicitly (not hide)

1. **Unbalanced groups (44 vs 10).** Valid for DESeq2, but power is asymmetric and
   the healthy group dominates the fitted dispersion. We will not over-interpret
   effect sizes for genes expressed only in a handful of patients.
2. **No age/sex/batch covariates.** Severe patients are typically older with
   comorbidities; age and disease status are therefore partly confounded. Any
   "COVID vs healthy" result is a *severity + age + hospital-care* contrast, not a
   pure viral effect.
3. **Candidate batch structure.** GEO gives no batch field, but the sample titles
   suggest grouping (`-C` suffix vs no suffix; `Code_Patient` prefixes `001-`,
   `002-`, `051-`). In Phase 3 we will test whether this structure explains PC1/PC2.
   We will **not** silently add it as a covariate: if it is perfectly nested within
   group it cannot be estimated, and adding it blindly would make the model
   unidentifiable.
4. **Non-integer "counts".** The deposited matrix contains *estimated* counts from
   an EM-based quantifier (values such as `9.0000000650484` or `133.1436` are
   expected counts, not raw tallies). DESeq2 accepts these (they are the same kind
   of input `tximport` supplies), and it will emit a message about non-integer
   values. We will document it instead of silently rounding.
5. **Gene identifiers are symbols only** (A1BG, A1CF, …). Symbol-based mapping to
   Entrez/Ensembl for enrichment must handle duplicates and aliases — a topic for
   Phase 7.
6. **No external validation cohort** inside this project; any biological claim stays
   hypothesis-generating unless we add one.

---

## 7. Verified file structure of the raw count matrix

Checked by reading the beginning of the deposited file:

| Row | Content |
|---|---|
| 1 | `Sample_sheet` + 54 sample labels (`507-V`, `1189-V`, …, `1-C`, …, `101`) |
| 2 | `Sample_ID` + internal/submitter sample identifiers |
| 3 | `Code_Patient` + de-identified patient codes |
| 4 … end | gene symbol in column 1, then 54 numeric columns |

- Separator: **tab** (verify with `readLines()` in Phase 2 — some browsers render
  tabs as spaces).
- Values: expected counts (non-integer), no missing cells observed.
- No Ensembl IDs, no separate annotation column.

This matters: a naive `read.csv(..., row.names = 1)` would silently treat the
three header rows as genes. Phase 2's script parses them explicitly.

---

## 8. Alternatives if we need a second dataset later (all verified today)

| Accession | Why we might switch | Caveat |
|---|---|---|
| **GSE152418** | 17 COVID-19 vs 17 healthy PBMC, raw counts file present, balanced design | PBMC, smaller effect size, check publication before use |
| **GSE150910** | Idiopathic pulmonary fibrosis vs control, gene-level counts present, larger n | Bigger download; chronic disease; needs careful filtering |
| **GSE50760** | Paired normal/primary/metastasis design, superb paired-design teaching value | **FPKM only on GEO** → must re-quantify from SRA FASTQ (out of scope for phase 1–9) |

---

## 9. Citation (BibTeX)

```bibtex
@article{levy2021cd177,
  title   = {CD177, a specific marker of neutrophil activation, is associated with
             coronavirus disease 2019 severity and death},
  author  = {L{\'e}vy, Yves and Wiedemann, Aur{\'e}lie and Hejblum, Boris P. and
             Durand, M{\'e}lany and Lefebvre, C{\'e}cile and Sur{\'e}naud, Mathieu and
             others and Thi{\'e}baut, Rodolphe},
  journal = {iScience},
  volume  = {24},
  number  = {7},
  pages   = {102711},
  year    = {2021},
  doi     = {10.1016/j.isci.2021.102711},
  note    = {Data: NCBI GEO GSE171110}
}
```

---

## 10. Verification log (reproducible checks)

| Check | Method | Result |
|---|---|---|
| Supplementary file listing | `ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171110/suppl/` | 2 files: raw + norm counts |
| Sample number and titles | NCBI E-utilities `esummary` (db=gds, id=200171110) | 54 samples, 10 "Healthy", 44 "Severe Covid-19" |
| Overall design string | `GSE171110_series_matrix.txt.gz` | "44 covid-19 patients and 10 Healthy donnors" |
| Characteristics field | same series matrix | only `status:` — no age/sex/batch |
| Platform | `esummary` + series matrix | GPL16791, Illumina HiSeq 2500 |
| Publication link | `esummary` `pubmedids` → `esummary` db=pubmed | PMID 34127958, iScience 24(7):102711 |
| Count file header | first rows of `GSE171110_Data_RNAseq_raw_counts_geo.txt.gz` | 3 annotation rows, then gene symbols |
| Alternative candidates | GEO FTP `suppl/` listings for GSE50760, GSE142279, GSE52778, GSE150910, GSE152418 | see screening log, section 2 |
