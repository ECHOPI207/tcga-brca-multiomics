# Data dictionary — TCGA-BRCA Multi-Omics

Sources: GDC API (api.gdc.cancer.gov) open-access files; TCGA PanCancer
Atlas clinical files via cBioPortal datahub. Cite GDC/TCGA on reuse.

## Cohort fields (data/raw/clinical_cohort.csv)
| Field | Meaning |
|---|---|
| case_id | TCGA case submitter id (TCGA-XX-XXXX) |
| age_at_index | Age at diagnosis (years, GDC demographic) |
| stage | AJCC pathologic stage (GDC diagnoses) |
| vital_status / days_to_death / days_to_last_follow_up | Survival source fields |
| os_days | days_to_death if dead else days_to_last_follow_up |
| os_event | 1 = Dead, 0 = censored |
| pam50 | PanCancer Atlas PAM50 subtype: LumA, LumB, Basal, Her2, Normal |
| er_status / pr_status / her2_status | IHC receptor status (PanCancer Atlas) |

## Expression
STAR augmented gene counts (GDC): `unstranded` counts aggregated to gene
name; `tpm_unstranded` for TPM. DESeq2 (pydeseq2) on genes with count >= 10
in >= 10% of samples; significant = padj < 0.05 and |log2FC| > 1.

## Mutations
Masked somatic MAFs; non-synonymous classes only (missense, nonsense,
frameshift, in-frame indel, splice, start-site, nonstop). Frequency = cases
with >= 1 such mutation in the gene / cases with a MAF.

## Survival
Kaplan–Meier per PAM50 subtype and ER status; multivariate log-rank across
subtypes; Cox PH with age (per year), stage (ordinal I–IV), subtype
(LumA reference).
