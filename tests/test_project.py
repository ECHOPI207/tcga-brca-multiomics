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
