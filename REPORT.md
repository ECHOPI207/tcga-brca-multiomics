# TCGA-BRCA Multi-Omics Analysis — report

## Question
In breast cancer, how do molecular subtype, gene expression, somatic
mutations and survival fit together — answered end-to-end on real TCGA data
with a reproducible pipeline?

## Data and cohort (sampling stated plainly)
Open-access TCGA-BRCA data from the GDC API: case clinical records, STAR
gene-count files, masked somatic mutation MAFs. PAM50 subtype and ER/PR/HER2
IHC status come from the TCGA PanCancer Atlas clinical files (cBioPortal
datahub mirror), merged on case id. This is a **sampled cohort, not all of
TCGA-BRCA**: of 1,098 GDC cases, tumor cases with survival
data and a PAM50 call were stratified by subtype (up to 40 per subtype,
seeded deterministic shuffle), giving **195 tumor cases**
(Basal 40, LumB 40, Her2 40, LumA 40, Normal 35) and **50 solid-tissue-normal samples**.
Expression: 195 tumor + 50 normal STAR files,
59,427 genes after name-level aggregation. Mutations:
183 tumor MAFs.

## Findings
- **Differential expression (DESeq2, tumor vs normal):** 6,848
  genes at padj < 0.05 and |log2FC| > 1 (4,218 up, 2,630 down).
  Strongest up: CST1 (+7.9), CASP14 (+7.7), DSCAM-AS1 (+7.6). Strongest down: LEP (-6.4), FP325317.1 (-6.3), LINCADL (-6.0). No pathway or
  signature analysis was run here, so the direction of individual genes is
  reported without a programme-level reading of it.
- **The tumour-vs-normal contrast is confounded with tissue source site.** The normals come from 6 TCGA source sites and the tumours from 25; site BH alone supplies 64.0% of the normals against 13.8% of the tumours, and 15 of the normals come from cases that also contributed a tumour. A `~sample_type` model cannot separate a tumour effect from a site effect, so the same contrast was refitted two more ways (`analysis.py --confounding-check`, which runs from a clone). Adjusting for site within the sites that have both (`~tss + sample_type`, 113 samples) gives 6,366 genes, 5,582 of the baseline's; the 15 matched pairs (`~case_id + sample_type`) give 6,530, 4,534 of the baseline's. **4,200 genes are significant under all three designs**, and that is the set to quote: the headline 6,848 is the upper bound a confounded design produces. Per-model counts in `tables/de_model_comparison.csv`, the shared set in `tables/de_robust_genes.csv`, the site breakdown in `tables/site_distribution.csv`.

- **Mutation landscape:** TP53 mutated in 53.0% of tumors, PIK3CA
  28.4%, GATA3 6.6%, CDH1 8.7%; median
  39 non-synonymous mutations per tumor.
  TP53's share is higher than in unselected TCGA-BRCA because the
  subtype-balanced design oversamples Basal/Her2 tumors — a sampling
  consequence, stated rather than hidden.
  The oncoplot shows the expected structure: TP53 concentrated in Basal/Her2,
  PIK3CA/GATA3/CDH1 in luminal tumors.
- **Survival (honestly underpowered):** only 26 deaths among
  195 cases, so Kaplan–Meier curves by PAM50 do **not**
  separate significantly in this sampled cohort (log-rank
  p = 0.41); ER-positive vs ER-negative
  p = 0.48. The full TCGA-BRCA cohort shows the known
  subtype survival gradient; a 195-case subtype-balanced sample with 26
  events cannot resolve it, and the report says so rather than dressing up
  noise. Median OS by subtype (years): LumA 8.93, LumB not reached, Basal not reached, Her2 17.68, Normal 11.68.
- **Cox model** (age + stage + subtype, LumA reference, n=175;
  ridge penalizer 0.1 because only 26 deaths make unpenalized
  subtype dummies separate — treat HRs as exploratory):
  stage per level HR 1.48 (95% CI 0.87–2.51, p=0.14); Basal HR 1.04 (95% CI 0.43–2.54, p=0.93);
  Her2 HR 1.09 (95% CI 0.45–2.68, p=0.84); LumB HR 1.53 (95% CI 0.65–3.57, p=0.33); age per year
  HR 1.02 (95% CI 0.99–1.05, p=0.23).
- **Receptor expression sanity check:** ESR1 is highest in luminal subtypes
  and lowest in Basal, ERBB2 peaks in Her2 — the expression data reproduce
  the subtype definitions, validating the merge.

## Deliverables
`download_data.py` (documented GDC queries + sampling), `analysis.py`
(DESeq2, mutation landscape, Kaplan–Meier/log-rank, Cox PH), `figures/`
(volcano, KM curves, oncoplot, mutation frequencies, subtype boxplots),
`tables/*.csv`, count/TPM matrices, case-study PDF.

## Limits
Sampled cohort (subtype-balanced by design, so subtype frequencies are not
population frequencies); TCGA is a retrospective, treatment-era-mixed cohort;
survival associations are not causal; DESeq2 on name-aggregated counts;
masked MAFs only (open access). Results describe this sampled cohort, not
all TCGA-BRCA. Data: TCGA/GDC open access — cite GDC and TCGA in any reuse.

## Reproduce
```bash
python3 download_data.py && python3 analysis.py && python3 build_report.py
python3 test_project.py
```
