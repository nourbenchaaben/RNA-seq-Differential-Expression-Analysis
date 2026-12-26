# `data/` — data layout

**Nothing in `data/raw/` or `data/processed/` is versioned in Git.**
The `.gitignore` keeps these folders empty in the public repository; every file
below is re-created deterministically by the scripts in `scripts/`.

## Layout

```
data/
├── raw/          original files exactly as downloaded (never edited by hand)
└── processed/    objects created by our scripts (metadata tables, RDS objects)
```

## Dataset

| Item | Value |
|---|---|
| Accession | **GSE171110** (NCBI GEO) |
| Design | 44 severe COVID-19 patients **vs** 10 healthy donors, whole blood |
| Platform | GPL16791 — Illumina HiSeq 2500 (*Homo sapiens*) |
| Count matrix | `GSE171110_Data_RNAseq_raw_counts_geo.txt.gz` (4.4 MB) |
| Normalized matrix | `GSE171110_Data_RNAseq_norm_counts_geo.txt.gz` (8.1 MB) — *not used for DE* |
| Sample metadata | `GSE171110_series_matrix.txt.gz` |

## Direct download links (copy/paste in a browser or use `scripts/02_download_data.R`)

- Raw counts:
  `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171110/suppl/GSE171110_Data_RNAseq_raw_counts_geo.txt.gz`
- Series matrix (sample metadata):
  `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171110/matrix/GSE171110_series_matrix.txt.gz`
- GEO landing page:
  `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171110`

## Files this project expects in `data/raw/`

```
data/raw/GSE171110_Data_RNAseq_raw_counts_geo.txt.gz
data/raw/GSE171110_series_matrix.txt.gz
```

## Files this project creates in `data/processed/`

| File | Created by | Content |
|---|---|---|
| `counts_raw.rds` | `scripts/02_download_data.R` | gene x sample matrix used by the pipeline (exact, no CSV round-trip) |
| `counts_raw.csv` | `scripts/02_download_data.R` | same matrix, human-readable |
| `sample_metadata.csv` | `scripts/02_download_data.R` | one row per sample: GSM, label, group, title suffix, patient code |
| `dds_filtered.rds` | `scripts/03_qc_filtering.R` | `DESeqDataSet` after low-count filtering |
| `vsd_qc.rds` | `scripts/03_qc_filtering.R` | VST object used for QC (blind to group) |
| `vsd.rds` | `scripts/04_exploratory_analysis.R` | VST object used for figures |
| `dds_de.rds` | `scripts/05_differential_expression.R` | fitted model (size factors, dispersions, results) |

> Why keep raw and processed separate? So a mistake in processing can never
> corrupt the downloaded original, and so anyone can re-run the pipeline from
> the same starting point.
