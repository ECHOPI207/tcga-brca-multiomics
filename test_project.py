"""Offline verification tests for the TCGA-BRCA multi-omics project."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent


def check(cond, msg):
    print(("PASS" if cond else "FAIL"), "-", msg)
    if not cond:
        raise AssertionError(msg)


def main():
    s = json.loads((HERE / "summary.json").read_text())
    meta = json.loads((HERE / "data/raw/download_meta.json").read_text())
    check(s["cohort_cases"] == meta["selected_tumors"],
          "cohort cases = selected tumor downloads")
    check(s["tumor_samples"] + s["normal_samples"] ==
          meta["selected_tumors"] + meta["selected_normals"],
          "expression samples reconcile with download manifest")
    check(sum(s["subtype_counts"].values()) == s["cohort_cases"],
          "subtype counts sum to cohort")
    check(all(v <= 40 for v in s["subtype_counts"].values()),
          "stratified sampling cap respected (<=40/subtype)")

    counts = pd.read_csv(HERE / "data/counts_matrix.csv.gz", index_col=0)
    check(counts.shape == (s["genes_in_matrix"],
                           s["tumor_samples"] + s["normal_samples"]),
          "counts matrix shape matches summary")
    check((counts.values >= 0).all(), "counts non-negative")

    de = pd.read_csv(HERE / "tables/de_results_all.csv")
    sig = de[(de["padj"] < 0.05) & (de["log2FoldChange"].abs() > 1)]
    check(len(sig) == s["de_significant"], "DE significant count reconciles")
    check(de["padj"].between(0, 1).all(), "padj within [0,1]")

    freq = pd.read_csv(HERE / "tables/mutation_frequencies.csv").set_index("Hugo_Symbol")
    for g in ["TP53", "PIK3CA", "GATA3", "CDH1"]:
        check(abs(freq.loc[g, "pct"] - s["mutation_pct"][g]) < 0.05,
              f"{g} frequency reconciles")
    check(freq["pct"].max() <= 100, "mutation percentages bounded")

    surv = s["survival"]
    check(0 < surv["deaths"] < surv["n_survival"], "survival events sane")
    check(0 <= surv["logrank_pam50_p"] <= 1, "log-rank p in [0,1]")
    cox = pd.read_csv(HERE / "tables/cox_hr.csv")
    check((cox["hr"] > 0).all() and (cox["ci_low"] <= cox["hr"]).all()
          and (cox["hr"] <= cox["ci_high"]).all(), "Cox HRs inside their CIs")

    clin = pd.read_csv(HERE / "data/raw/clinical_cohort.csv")
    check((clin["os_days"] > 0).all(), "all survival times positive")
    check(set(clin["pam50"].unique()) <= {"LumA", "LumB", "Basal", "Her2", "Normal"},
          "PAM50 values valid")

    for f in ["CASE_STUDY.pdf", "REPORT.md", "DATA_DICTIONARY.md", "README.md",
              "figures/volcano.png", "figures/km_pam50.png", "figures/oncoplot.png",
              "figures/subtype_expression.png", "tables/cohort_summary.csv"]:
        check((HERE / f).exists(), f"deliverable {f} exists")
    print("\nAll P5 tests passed.")


if __name__ == "__main__":
    main()
