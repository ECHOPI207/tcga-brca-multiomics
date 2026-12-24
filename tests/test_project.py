"""Offline verification tests for the TCGA-BRCA multi-omics analysis."""
import json
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]

@pytest.fixture(scope="module")
def summary():
    return json.loads((HERE / "summary.json").read_text())

@pytest.fixture(scope="module")
def meta():
    return json.loads((HERE / "data/raw/download_meta.json").read_text())

def test_cohort_totals(summary, meta):
    assert summary["tumor_samples"] == 195 and summary["normal_samples"] == 50

def test_counts_matrix_shape(summary):
    counts = pd.read_csv(HERE / "data/counts_matrix.csv.gz", index_col=0) if (HERE / "data/counts_matrix.csv.gz").exists() else None
    if counts is None:
        pytest.skip("count matrix fetched by download_data.py")
    assert counts.shape == (summary["genes_in_matrix"], summary["tumor_samples"] + summary["normal_samples"])
    assert (counts.values >= 0).all()

@pytest.fixture(scope="module")
def de():
    return pd.read_csv(HERE / "tables/de_results_all.csv")

def test_de_significant_reconciles(de, summary):
    sig = de[(de["padj"] < 0.05) & (de["log2FoldChange"].abs() > 1)]
    assert len(sig) == summary["de_significant"]

def test_padj_bounded(de):
    assert de["padj"].between(0, 1).all()

@pytest.fixture(scope="module")
def freq():
    return pd.read_csv(HERE / "tables/mutation_frequencies.csv").set_index("Hugo_Symbol")

@pytest.mark.parametrize("g", ["TP53", "PIK3CA", "GATA3", "CDH1"])
def test_mutation_frequency_reconciles(freq, summary, g):
    assert abs(freq.loc[g, "pct"] - summary["mutation_pct"][g]) < 0.05

def test_mutation_percentages_bounded(freq):
    assert freq["pct"].max() <= 100

def test_survival_events_sane(summary):
    surv = summary["survival"]
    assert 0 < surv["deaths"] < surv["n_survival"]

def test_logrank_p_valid(summary):
    assert 0 <= summary["survival"]["logrank_pam50_p"] <= 1

def test_cox_hrs_inside_cis():
    cox = pd.read_csv(HERE / "tables/cox_hr.csv")
    assert (cox["hr"] > 0).all() and (cox["ci_low"] <= cox["hr"]).all() and (cox["hr"] <= cox["ci_high"]).all()

def test_clinical_cohort():
    clin = pd.read_csv(HERE / "data/raw/clinical_cohort.csv")
    assert (clin["os_days"] > 0).all()
    assert set(clin["pam50"].unique()) <= {"LumA", "LumB", "Basal", "Her2", "Normal"}

@pytest.mark.parametrize("f", ["CASE_STUDY.pdf", "REPORT.md", "DATA_DICTIONARY.md", "README.md",
                               "figures/volcano.png", "figures/km_pam50.png", "figures/oncoplot.png",
                               "figures/subtype_expression.png", "tables/cohort_summary.csv"])
def test_deliverable_exists(f):
    assert (HERE / f).exists(), f"deliverable {f} exists"


# --- the tumour-vs-normal contrast and its confounding -------------------
# The baseline design cannot separate a tumour effect from a tissue source
# site effect. These tests pin what the refits found, so the headline gene
# count cannot drift back to being quoted on its own.

@pytest.fixture(scope="module")
def confounding():
    return json.loads((HERE / "de_confounding.json").read_text())


def test_site_confounding_is_real():
    meta = pd.read_csv(HERE / "tables" / "sample_metadata.csv")
    meta["tss"] = meta["sample_id"].str.split("-").str[1]
    tumour = meta[meta["sample_type"] == "Primary Tumor"]
    normal = meta[meta["sample_type"] == "Solid Tissue Normal"]
    assert normal["tss"].nunique() < tumour["tss"].nunique(), (
        "the normals come from fewer source sites than the tumours")
    top = normal["tss"].value_counts().idxmax()
    share_normal = (normal["tss"] == top).mean()
    share_tumour = (tumour["tss"] == top).mean()
    assert share_normal > 3 * share_tumour, (
        f"site {top} is {share_normal:.0%} of the normals against "
        f"{share_tumour:.0%} of the tumours, so sample type and site are not "
        "separable in a ~sample_type model")


def test_model_comparison_matches_the_recorded_run(confounding):
    table = pd.read_csv(HERE / "tables" / "de_model_comparison.csv")
    assert list(table["model"]) == [m["model"] for m in confounding["models"]]
    for row, recorded in zip(table.to_dict("records"), confounding["models"]):
        assert row["significant"] == recorded["significant"], row["model"]
        assert row["kept_from_baseline"] == recorded["kept_from_baseline"], row["model"]


def test_robust_set_is_smaller_than_the_headline(confounding, summary):
    robust = pd.read_csv(HERE / "tables" / "de_robust_genes.csv")
    assert len(robust) == confounding["robust_genes"]
    assert len(robust) < summary["de_significant"], (
        "the set that survives every design is a subset of the headline count")
    baseline = pd.read_csv(HERE / "tables" / "de_results_all.csv")
    sig = baseline[(baseline["padj"] < 0.05) & (baseline["log2FoldChange"].abs() > 1)]
    assert set(robust["gene"]) <= set(sig["gene"]), (
        "every robust gene is also significant in the baseline model")


def test_the_write_ups_quote_the_robust_set(confounding):
    robust = f"{confounding['robust_genes']:,}"
    for name in ("README.md", "REPORT.md"):
        text = (HERE / name).read_text()
        assert robust in text, f"{name} gives the number that survives every design"
        assert "tissue source site" in text, f"{name} says what the confounding is"
