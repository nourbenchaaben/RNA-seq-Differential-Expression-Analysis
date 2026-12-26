# Walkthrough: how to test this project and see what it does

Two tests, in this order. The first takes **60 seconds and needs no internet**;
the second is the real analysis.

---

## 1. Sixty-second offline test (do this first)

It generates its own synthetic data, so it verifies the code — parsing rules,
filtering, DESeq2 machinery, figure saving — without downloading anything.

```r
# RStudio, project root (RNAseq-DE-Analysis.Rproj open)
source("scripts/00_install_packages.R")    # once, 20-60 min
source("tests/run_tests.R")               # 60 s, every time you change something
```

**What you should see** (numbers will differ slightly, structure will not):

```text
--------------------------------------------------------------
RUNNING tests/test_io.R
--------------------------------------------------------------
                  check status
   counts: dimensions are genes x samples   PASS
   counts: sample labels preserved (dashes intact)   PASS
   counts: values round-trip exactly (annotation rows not parsed as genes)   PASS
   series matrix: group assignment correct   PASS
   filter: keeps genes detected in enough samples   PASS
   figures: save_figure() writes both PNG and PDF   PASS
--------------------------------------------------------------
RUNNING tests/test_de_pipeline.R
--------------------------------------------------------------
   normalisation: size factors track simulated library sizes   PASS
   sensitivity: >= 80% of planted up genes recovered   PASS
   FDR: false-positive rate among null genes stays controlled   PASS
   ranking: >= 90% of the top-100 by padj are true positives   PASS
==============================================================
ALL CHECKS PASSED (16 checks)
```

### Why these particular checks matter

| Check | What it proves |
|---|---|
| `values round-trip exactly` | the parser does **not** turn the three annotation rows into genes — the single most common way to silently corrupt a GEO analysis |
| `sample labels preserved` | labels like `1-C` survive, so counts and metadata still join correctly |
| `group assignment correct` | the `status: Healthy` / `status: Severe Covid-19` strings map to the right factor levels |
| `>= 80% of planted genes recovered` | the DESeq2 calls are wired correctly (design, contrast, thresholds) |
| `false-positive rate ... controlled` | the FDR is doing its job — the pipeline is not "finding" DE genes everywhere |
| `size factors track library sizes` | normalisation works, so depth differences are not mistaken for biology |

If any check fails, stop there: the real run would fail too, and fixing it is
much easier on synthetic data.

---

## 2. The real analysis (~10 minutes)

```r
source("run_all.R")
```

This runs phases 2 → 8 and then knits the report. You can also run phases one at
a time (`source("scripts/02_download_data.R")`, …) — recommended the first time,
so a failure is immediately attributable to one phase.

### What each phase prints, and what it leaves behind

**Phase 2 — download and parse**

```text
downloading: https://ftp.ncbi.nlm.nih.gov/.../GSE171110_Data_RNAseq_raw_counts_geo.txt.gz
  saved 4.4 MB -> data/raw/...
Parsing count matrix ...
  parsed: 19,xxx genes x 54 samples
== Phase 2 summary ==
  dataset accession        GSE171110
  n_samples                54
  n_healthy                10
  n_severe_covid           44
  share_cells_non_integer  0.xxx
  ...
Top expressed genes by mean CPM: ...
  OK: globin transcripts do not dominate (globin depletion worked).
```

→ `data/processed/counts_raw.rds`, `sample_metadata.csv`,
`results/tables/phase2_data_summary.csv`

**Phase 3 — QC and filtering**

```text
== Phase 3: quality control ==
  matrix: 19,xxx genes x 54 samples
  missing values: 0
Filtering rule: >= 10 counts in >= 10 samples
  genes kept: 1x,xxx  (xx.x% of the matrix)
Outlier screen (median distance to all other samples):
  no sample flagged; all samples are kept.
Confounding check: suffix x group
  ...
```

→ 4 QC figures, 3 QC tables, `dds_filtered.rds`

**Phase 4 — exploratory** → `Fig5_pca_vst`, `Fig6_sample_correlation_heatmap`,
`pca_scores.csv`

**Phase 5 — differential expression**

```text
Coefficient tested: group_severe_covid_vs_healthy
== DE summary ==
  metric                                                       value
  genes in matrix (after low-count filter)                     ...
  up-regulated (padj < 0.05 and log2FC >= 1)                   ...
  down-regulated (padj < 0.05 and log2FC <= -1)                ...
Top 15 genes by adjusted p-value: ...
```

→ `DE_full.csv`, `DE_up.csv`, `DE_down.csv`, `DE_summary.csv`,
**`key_results.md`**, `Fig7_dispersion`

**Phase 6 — figures** → `Fig8_volcano`, `Fig8b_volcano_ggplot`, `Fig9_ma_plot`,
`Fig10_heatmap_top50`, `Fig11_bar_up_down`

**Phase 7 — interpretation**

```text
Mapped 1x,xxx of 1x,xxx symbols to Entrez IDs (xx.x%); universe = 1x,xxx genes
GO BP over-representation (up-regulated genes) ...
  1xx terms; top: neutrophil degranulation
Positive controls (publication reported neutrophil/CD177 up-regulation):
  gene      baseMean log2FoldChange      padj regulation
  CD177     ...      ...               ...    up
  ...
  recovered as significantly up-regulated: x / 6 publication-reported genes
  -> direction and significance agree with the source study
```

→ GO tables, `positive_control_genes.csv`, `Fig12`–`Fig15`

**Phase 8 + report** → `docs/session_info.txt`, manifests,
`report/analysis_report.html`

---

## 3. Where to look, in order

1. **`report/analysis_report.html`** — the whole analysis as one readable
   document, with every number generated from the CSVs. This is the deliverable
   to show a supervisor or an interviewer.
2. **`results/tables/key_results.md`** — five numbers. Paste them into the
   README's *Results* section.
3. **Three figures** that carry the story:
   - `Fig5_pca_vst` — do the groups separate without being told?
   - `Fig8_volcano` — what changes, and how confidently?
   - `Fig10_heatmap_top50` — do samples cluster by disease status on the DE genes?
4. **`Fig15_positive_control_genes`** — CD177 and neutrophil genes, the
   independent check against the published result.

---

## 4. How to know it worked (not just that it ran)

| Signal | Good | If not |
|---|---|---|
| Blind PCA (`Fig3`) | healthy and severe samples separate on PC1/PC2 | groups overlap → check labels in `sample_metadata.csv` |
| Dispersion (`Fig7`) | blue shrunken points hug the red trend | points scattered → model misfit, investigate before reading DE tables |
| MA plot (`Fig9`) | funnel narrows as mean expression rises | funnel inverted / wild at high counts → normalisation problem |
| Volcano (`Fig8`) | asymmetric, more up than down (expected in severe COVID blood) | a symmetric cloud of 5,000 hits suggests a confounded or mislabelled contrast |
| Positive controls (`Fig15`) | CD177 / neutrophil genes up in severe | mismatch → the pipeline is wrong, not the biology |
| DE counts | hundreds to a few thousand, not 10,000+ | 10,000+ usually means batch/composition dominating, or a threshold too loose |

---

## 5. If something fails

| Message | Cause | Fix |
|---|---|---|
| `Missing file: data/processed/...` | phases run out of order | `source("run_all.R")` |
| `Download failed or file is too small` | no internet / proxy | download the two files manually (links in `data/README.md`) into `data/raw/`, then re-run phase 2 |
| `Only N lines parsed` | file layout not as expected (e.g. converted to CSV) | re-download the `.txt.gz` untouched; inspect with `readLines(gzfile(path), n = 3)` |
| `contrast ... not found` | factor levels changed | always build metadata with `load_metadata()` |
| `there is no package called 'GO.db'` | installer run before `GO.db` was added | re-run `source("scripts/00_install_packages.R")` |
| enrichment table empty | no GO term passed FDR | not a bug — check the console text, report the count as 0 |
| report knits but figures missing | phases 6–7 not run | run them, then re-knit |

---

## 6. Show it to someone else

- **Supervisor / interviewer:** open `report/analysis_report.html`, then
  `docs/dataset_selection.md` (shows you verify sources, not trust them), then
  `tests/run_tests.R` (shows you test your own code) — three files that say more
  than any CV line.
- **GitHub visitor:** the README links all of the above; the CI badge proves the
  code parses.
- **Yourself, in six months:** `run_all.R` and `docs/session_info.txt`.
