# Portfolio materials

Everything here is derived from the analysis in this repository. Nothing is
invented: where a number is required, the placeholder tells you exactly which
file to read it from.

| File | Use it for |
|---|---|
| [`cv_project_description.md`](cv_project_description.md) | CV entry, 2-line and 5-line versions, skills line |
| [`linkedin_post.md`](linkedin_post.md) | announcement post (long + short), image plan, hashtags |
| [`interview_questions.md`](interview_questions.md) | 30 questions you will be asked about this project, with answers |

## The one rule

**Do not publish a number you have not generated.** Run the pipeline first:

```r
source("run_all.R")
```

then read:

- `results/tables/key_results.md` — headline DE numbers
- `results/tables/DE_summary.csv` — full breakdown
- `results/tables/GO_BP_ORA_up.csv`, `GO_BP_ORA_down.csv` — enrichment terms
- `results/tables/positive_control_genes.csv` — the validation genes
- `figures/` — the figures to attach

Every placeholder in these documents is written as `[…]` with the source file
named next to it.
