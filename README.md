# TCGA-BRCA Multi-Omics Analysis

[![CI](https://github.com/ECHOPI207/tcga-brca-multiomics/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/tcga-brca-multiomics/actions/workflows/ci.yml)

195 tumours vs 50 normals: 6,848 differentially expressed genes — and a survival result reported as underpowered, because it is.

## What it does
Differential expression, mutation frequency and survival analysis on a PAM50-stratified TCGA-BRCA cohort from the GDC.

## Key results (executed)
- 195 tumours + 50 normals; **6,848 DE genes**.
- TP53 mutated in 53.0%, PIK3CA in 28.4% of tumours.
- Survival: null result, honestly labelled underpowered (26 deaths, log-rank p=0.41) — no prognostic claim made.

## Reproduce
```bash
pip install -r requirements.txt
python download_data.py   # GDC cohort -> data/
python analysis.py        # DE, mutations, survival
python test_project.py
```

---

**Author:** Mohamed Mostafa Mohamed — Health & Biomedical Informatics
**Portfolio:** https://echopi207.github.io/biomedical-informatics-portfolio/
