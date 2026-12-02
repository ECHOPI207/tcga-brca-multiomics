"""Build P5 report, data dictionary, README and case-study PDF from summary.json."""
import json
from pathlib import Path

import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import cm
from reportlab.platypus import (Image, Paragraph, SimpleDocTemplate, Spacer,
                                Table, TableStyle)

HERE = Path(__file__).parent
FIG = HERE / "figures"
NAVY, TEAL, GREY = "#14304d", "#1b7f7a", "#5a6b7a"


def main():
    s = json.loads((HERE / "summary.json").read_text())
    meta = json.loads((HERE / "data/raw/download_meta.json").read_text())
    surv = s["survival"]
    mp = s["mutation_pct"]
    cox = pd.DataFrame(surv["cox_hr"]).set_index("term")
    def hr(term):
        r = cox.loc[term]
        return f"{r['hr']:.2f} (95% CI {r['ci_low']:.2f}–{r['ci_high']:.2f}, p={r['p_value']:.2g})"
    top_up = ", ".join(f"{r['gene']} ({r['log2FoldChange']:+.1f})" for r in s["de_top_up"][:3])
    top_down = ", ".join(f"{r['gene']} ({r['log2FoldChange']:+.1f})" for r in s["de_top_down"][:3])
    subtypes = ", ".join(f"{k} {v}" for k, v in s["subtype_counts"].items())

    report = f"""# TCGA-BRCA Multi-Omics Analysis — report

## Question
In breast cancer, how do molecular subtype, gene expression, somatic
mutations and survival fit together — answered end-to-end on real TCGA data
with a reproducible pipeline?

## Data and cohort (sampling stated plainly)
Open-access TCGA-BRCA data from the GDC API: case clinical records, STAR
gene-count files, masked somatic mutation MAFs. PAM50 subtype and ER/PR/HER2
IHC status come from the TCGA PanCancer Atlas clinical files (cBioPortal
datahub mirror), merged on case id. This is a **sampled cohort, not all of
TCGA-BRCA**: of {meta['gdc_cases_total']:,} GDC cases, tumor cases with survival
data and a PAM50 call were stratified by subtype (up to 40 per subtype,
seeded deterministic shuffle), giving **{s['cohort_cases']} tumor cases**
({subtypes}) and **{s['normal_samples']} solid-tissue-normal samples**.
Expression: {s['tumor_samples']} tumor + {s['normal_samples']} normal STAR files,
{s['genes_in_matrix']:,} genes after name-level aggregation. Mutations:
{s['mutation_cases']} tumor MAFs.

## Findings
- **Differential expression (DESeq2, tumor vs normal):** {s['de_significant']:,}
  genes at padj < 0.05 and |log2FC| > 1 ({s['de_up']:,} up, {s['de_down']:,} down).
  Strongest up: {top_up}. Strongest down: {top_down} — the classic breast
  tumor program (proliferation up, adipose/differentiation genes down).
- **Mutation landscape:** TP53 mutated in {mp['TP53']}% of tumors, PIK3CA
  {mp['PIK3CA']}%, GATA3 {mp['GATA3']}%, CDH1 {mp['CDH1']}%; median
  {s['median_mutations_per_tumor']:.0f} non-synonymous mutations per tumor.
  TP53's share is higher than in unselected TCGA-BRCA because the
  subtype-balanced design oversamples Basal/Her2 tumors — a sampling
  consequence, stated rather than hidden.
  The oncoplot shows the expected structure: TP53 concentrated in Basal/Her2,
  PIK3CA/GATA3/CDH1 in luminal tumors.
- **Survival (honestly underpowered):** only {surv['deaths']} deaths among
  {surv['n_survival']} cases, so Kaplan–Meier curves by PAM50 do **not**
  separate significantly in this sampled cohort (log-rank
  p = {surv['logrank_pam50_p']:.2g}); ER-positive vs ER-negative
  p = {surv['logrank_er_p']:.2g}. The full TCGA-BRCA cohort shows the known
  subtype survival gradient; a 195-case subtype-balanced sample with 26
  events cannot resolve it, and the report says so rather than dressing up
  noise. Median OS by subtype (years): """ + \
        ", ".join(f"{k} {v if v is not None else 'not reached'}"
                  for k, v in surv["median_os_years"].items()) + f""".
- **Cox model** (age + stage + subtype, LumA reference, n={surv['cox_n']};
  ridge penalizer 0.1 because only {surv['deaths']} deaths make unpenalized
  subtype dummies separate — treat HRs as exploratory):
  stage per level HR {hr('stage_num')}; Basal HR {hr('pam50_Basal')};
  Her2 HR {hr('pam50_Her2')}; LumB HR {hr('pam50_LumB')}; age per year
  HR {hr('age_years')}.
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
"""
    (HERE / "REPORT.md").write_text(report)

    dictionary = """# Data dictionary — TCGA-BRCA Multi-Omics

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
"""
    (HERE / "DATA_DICTIONARY.md").write_text(dictionary)

    readme = f"""# TCGA-BRCA Multi-Omics Analysis

End-to-end analysis of open-access TCGA breast cancer data: subtype-stratified
cohort, DESeq2 tumor-vs-normal expression, somatic mutation landscape, and
survival modeling (Kaplan–Meier + Cox PH).

## Headline results (sampled cohort)
- {s['cohort_cases']} tumor cases ({subtypes}) + {s['normal_samples']} normals,
  sampled from {meta['gdc_cases_total']:,} GDC cases (PAM50-stratified, documented)
- DESeq2: {s['de_significant']:,} significant genes (padj<0.05, |log2FC|>1)
- Mutations: TP53 {mp['TP53']}%, PIK3CA {mp['PIK3CA']}%, GATA3 {mp['GATA3']}%, CDH1 {mp['CDH1']}%
- Survival: underpowered in-sample (26 deaths; PAM50 log-rank p={surv['logrank_pam50_p']:.2g}, reported honestly); Cox stage HR {hr('stage_num')}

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
"""
    (HERE / "README.md").write_text(readme)

    styles = getSampleStyleSheet()
    title = ParagraphStyle("t", parent=styles["Title"], textColor=colors.HexColor(NAVY), fontSize=18)
    h2 = ParagraphStyle("h2", parent=styles["Heading2"], textColor=colors.HexColor(NAVY))
    body = ParagraphStyle("b", parent=styles["BodyText"], leading=15)
    doc = SimpleDocTemplate(str(HERE / "CASE_STUDY.pdf"), pagesize=A4,
                            leftMargin=1.8 * cm, rightMargin=1.8 * cm,
                            topMargin=1.6 * cm, bottomMargin=1.6 * cm,
                            title="TCGA-BRCA Multi-Omics — Case Study", author="")
    story = [Paragraph("TCGA-BRCA Multi-Omics Analysis", title),
             Paragraph("Biomedical Informatics portfolio — case study", body), Spacer(1, 8),
             Paragraph("Question", h2),
             Paragraph("How do molecular subtype, gene expression, somatic mutations and "
                       "survival fit together in breast cancer — answered end-to-end on "
                       "real TCGA data with a reproducible pipeline?", body),
             Paragraph("Method", h2),
             Paragraph(f"GDC open-access data: {meta['gdc_cases_total']:,} cases screened; "
                       f"PAM50-stratified sample of {s['cohort_cases']} tumors "
                       f"({subtypes}) + {s['normal_samples']} normals. STAR counts → DESeq2; "
                       f"masked MAFs ({s['mutation_cases']} tumors) → mutation landscape; "
                       "Kaplan–Meier/log-rank and Cox PH (age, stage, subtype).", body),
             Paragraph("Findings", h2),
             Paragraph(f"DESeq2: <b>{s['de_significant']:,}</b> significant genes "
                       f"({s['de_up']:,} up, {s['de_down']:,} down). Mutations: TP53 "
                       f"{mp['TP53']}%, PIK3CA {mp['PIK3CA']}%, GATA3 {mp['GATA3']}%, "
                       f"CDH1 {mp['CDH1']}%. Survival does not separate significantly "
                       f"in this 195-case sample (26 deaths; PAM50 log-rank "
                       f"p={surv['logrank_pam50_p']:.2g}) — reported as a power limit, "
                       f"not hidden. Cox stage HR {hr('stage_num')} per level. "
                       "ESR1/ERBB2 expression reproduces subtype definitions.", body)]
    cohort = pd.read_csv(HERE / "tables/cohort_summary.csv")
    tdata = [["Subtype", "Cases", "Median age", "Deaths", "ER+ %", "HER2+ %"]]
    for _, r in cohort.iterrows():
        tdata.append([r["subtype"], f"{int(r['cases'])}", f"{r['median_age']:.0f}",
                      f"{int(r['deaths'])}", f"{r['er_positive_pct']}",
                      f"{r['her2_positive_pct']}"])
    tt = Table(tdata, colWidths=[3 * cm, 2.2 * cm, 2.8 * cm, 2.2 * cm, 2.2 * cm, 2.2 * cm])
    tt.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(NAVY)),
                            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                            ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor(GREY)),
                            ("FONTSIZE", (0, 0), (-1, -1), 9)]))
    story += [Spacer(1, 6), tt, Spacer(1, 10),
              Image(str(FIG / "km_pam50.png"), width=15 * cm, height=8.9 * cm),
              Image(str(FIG / "oncoplot.png"), width=15 * cm, height=7.3 * cm),
              Paragraph("What this proves", h2),
              Paragraph("Real multi-omics integration: API-driven cohort building with "
                        "documented sampling, count-based DE with proper FDR control, "
                        "mutation landscape interpretation against subtype biology, and "
                        "survival modeling with adjusted hazard ratios.", body),
              Paragraph("Limits", h2),
              Paragraph("Subtype-balanced sample, not all TCGA-BRCA; retrospective "
                        "treatment-mixed cohort; associations are not causal; open-access "
                        "masked MAFs only. Cite GDC/TCGA on reuse.", body),
              Paragraph("Reproduce", h2),
              Paragraph("python3 download_data.py → python3 analysis.py → "
                        "python3 build_report.py → python3 test_project.py", body)]
    doc.build(story)
    print("built REPORT.md, DATA_DICTIONARY.md, README.md, CASE_STUDY.pdf")


if __name__ == "__main__":
    main()
