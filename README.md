# TCGA-BRCA Multi-Omics Analysis

[![CI](https://github.com/ECHOPI207/tcga-brca-multiomics/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/tcga-brca-multiomics/actions/workflows/ci.yml)

195 tumours vs 50 normals: 6,848 differentially expressed genes, of which 4,200 hold up once tissue source site is accounted for — and a survival result reported as underpowered, because it is.

## What it does
Differential expression, mutation frequency and survival analysis on a PAM50-stratified TCGA-BRCA cohort from the GDC.

## Key results (executed)
- 195 tumours + 50 normals; **6,848 DE genes** at padj<0.05, |log2FC|>1.
- **4,200 of them survive all three designs.** The baseline `~sample_type` model is confounded with tissue source site: the normals come from 6 sites and the tumours from 25, site BH supplies 64.0% of the normals against 13.8% of the tumours, and 15 normals come from cases that also gave a tumour. Refitting with site, and on the matched pairs, leaves 4,200 genes significant every way. Quote that number, not the headline.
- TP53 mutated in 53.0%, PIK3CA in 28.4% of tumours.
- Survival: null result, honestly labelled underpowered (26 deaths, log-rank p=0.41) — no prognostic claim made.

## Contents
| File | Purpose |
|---|---|
| `download_data.py` | GDC API queries, subtype merge, deterministic sampling, downloads |
| `analysis.py` | DE, mutations, survival, figures, tables, summary |
| `build_report.py` | Report, dictionary, README, case-study PDF |
| `figures/` | Volcano, KM curves, oncoplot, mutation frequencies, subtype boxplots |
| `tables/` | Cohort summary, DE results, mutation frequencies, Cox HRs |
| `data/` | Raw downloads + count/TPM matrices |
| `test_project.py` | Offline verification tests |

## Run
```bash
python3 download_data.py && python3 analysis.py && python3 build_report.py
python3 test_project.py
```

## Data use
TCGA/GDC open-access data only; cite the GDC and TCGA. Sampled cohort —
subtype frequencies are by design, not population estimates. Not for
clinical use.
