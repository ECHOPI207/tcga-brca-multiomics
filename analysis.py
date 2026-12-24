"""TCGA-BRCA multi-omics analysis: cohort, DE, mutations, survival.

Inputs are the files fetched by download_data.py (GDC STAR counts + masked
MAFs, GDC clinical, PanCancer Atlas PAM50/receptor calls). Every number in
summary.json is recomputed here from those files.
"""
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

HERE = Path(__file__).parent
RAW = HERE / "data" / "raw"
FIG = HERE / "figures"; FIG.mkdir(exist_ok=True)
TABLES = HERE / "tables"; TABLES.mkdir(exist_ok=True)
NAVY, TEAL, GREY, RUST = "#14304d", "#1b7f7a", "#5a6b7a", "#b4552d"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "text.color": NAVY,
                     "axes.labelcolor": NAVY, "xtick.color": NAVY, "ytick.color": NAVY})
SUBTYPES = ["LumA", "LumB", "Basal", "Her2", "Normal"]
SUB_COLORS = {"LumA": "#1b7f7a", "LumB": "#3d6e9e", "Basal": "#b4552d",
              "Her2": "#8e5ea2", "Normal": "#7a9e43"}
NONSYN = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
          "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site",
          "Translation_Start_Site", "Nonstop_Mutation"}


def save(fig, name):
    fig.tight_layout(); fig.savefig(FIG / name, dpi=200); plt.close(fig)


def load_star(manifest):
    counts, tpm, meta = {}, {}, []
    for r in manifest.itertuples():
        df = pd.read_csv(RAW / "star" / r.file_name, sep="\t", comment="#")
        df = df[~df["gene_id"].str.startswith("N_")]
        df["gene"] = df["gene_name"]
        g = df.groupby("gene")[["unstranded", "tpm_unstranded"]].sum()
        counts[r.sample_id] = g["unstranded"]
        tpm[r.sample_id] = g["tpm_unstranded"]
        meta.append({"sample_id": r.sample_id, "case_id": r.case_id,
                     "sample_type": r.sample_type})
    return (pd.DataFrame(counts).fillna(0).astype(int),
            pd.DataFrame(tpm).fillna(0), pd.DataFrame(meta))


def de_analysis(counts, meta):
    cache = TABLES / "de_results_all.csv"
    if cache.exists():  # DESeq2 is the slow step; reuse on reruns
        res = pd.read_csv(cache)
    else:
        keep = (counts >= 10).sum(axis=1) >= max(5, int(0.1 * counts.shape[1]))
        sub = counts[keep]
        meta_i = meta.set_index("sample_id")
        dds = DeseqDataSet(counts=sub.T, metadata=meta_i.loc[sub.columns],
                           design="~sample_type", quiet=True)
        dds.deseq2()
        stats = DeseqStats(dds, contrast=["sample_type", "Primary Tumor",
                                          "Solid Tissue Normal"], quiet=True)
        stats.summary()
        res = stats.results_df.reset_index().rename(columns={"index": "gene"})
        res = res.dropna(subset=["padj"])
        res.to_csv(cache, index=False)
    sig = res[(res["padj"] < 0.05) & (res["log2FoldChange"].abs() > 1)]
    top = res.reindex(res["padj"].sort_values().index).head(50)
    top.to_csv(TABLES / "de_top50.csv", index=False)
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ns = res[~res.index.isin(sig.index)]
    ax.scatter(ns["log2FoldChange"], -np.log10(ns["padj"].clip(lower=1e-300)),
               s=4, color=GREY, alpha=0.5)
    ax.scatter(sig["log2FoldChange"], -np.log10(sig["padj"].clip(lower=1e-300)),
               s=6, color=RUST, alpha=0.7)
    for _, r in top.head(8).iterrows():
        ax.annotate(r["gene"], (r["log2FoldChange"], -np.log10(max(r["padj"], 1e-300))),
                    fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.axhline(-np.log10(0.05), color=NAVY, ls="--", lw=0.8)
    ax.axvline(1, color=NAVY, ls="--", lw=0.8); ax.axvline(-1, color=NAVY, ls="--", lw=0.8)
    ax.set_title("Tumor vs normal differential expression (DESeq2)", loc="left",
                 fontweight="bold")
    ax.set_xlabel("log2 fold change (tumor / normal)"); ax.set_ylabel("-log10 padj")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "volcano.png")
    return res, sig


def mutation_analysis(manifest, clinical):
    frames = []
    for r in manifest.itertuples():
        path = RAW / "maf" / r.file_name
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as fh:
            lines = [ln for ln in fh if not ln.startswith("#")]
        from io import StringIO
        m = pd.read_csv(StringIO("".join(lines)), sep="\t", low_memory=False)
        m["case_id"] = r.case_id
        frames.append(m[["case_id", "Hugo_Symbol", "Variant_Classification"]])
    mut = pd.concat(frames, ignore_index=True)
    mut = mut[mut["Variant_Classification"].isin(NONSYN)]
    n_cases = manifest["case_id"].nunique()
    freq = (mut.drop_duplicates(["case_id", "Hugo_Symbol"])
            .groupby("Hugo_Symbol")["case_id"].nunique()
            .rename("mutated_cases").reset_index())
    freq["pct"] = (100 * freq["mutated_cases"] / n_cases).round(1)
    freq = freq.sort_values("pct", ascending=False)
    freq.to_csv(TABLES / "mutation_frequencies.csv", index=False)
    top_genes = freq.head(15)["Hugo_Symbol"].tolist()

    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    d = freq.head(12).iloc[::-1]
    ax.barh(d["Hugo_Symbol"], d["pct"], color=TEAL)
    for i, v in enumerate(d["pct"]):
        ax.text(v + 0.4, i, f"{v}%", va="center", fontsize=8)
    ax.set_title(f"Most frequently mutated genes (n={n_cases} tumors)", loc="left",
                 fontweight="bold")
    ax.set_xlabel("% of tumors with a non-synonymous mutation")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "mutation_frequencies.png")

    # Oncoplot-style matrix: top genes x cases ordered by subtype
    clin = clinical.set_index("case_id")
    cases = [c for c in manifest["case_id"].unique() if c in clin.index]
    cases = sorted(cases, key=lambda c: (SUBTYPES.index(clin.loc[c, "pam50"])
                                         if clin.loc[c, "pam50"] in SUBTYPES else 9, c))
    def vclass(v):
        if v == "Missense_Mutation":
            return 1
        if v in {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
                 "Splice_Site", "Nonstop_Mutation"}:
            return 2
        return 3
    mat = np.zeros((len(top_genes), len(cases)))
    lookup = {(r.case_id, r.Hugo_Symbol): vclass(r.Variant_Classification)
              for r in mut.itertuples()}
    for i, g in enumerate(top_genes):
        for j, c in enumerate(cases):
            mat[i, j] = lookup.get((c, g), 0)
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#eef2f5", TEAL, RUST, "#c9a227"])
    fig, (ax1, ax) = plt.subplots(2, 1, figsize=(9.5, 4.6),
                                  gridspec_kw={"height_ratios": [1, 12], "hspace": 0.08})
    sub_colors = [SUB_COLORS.get(clin.loc[c, "pam50"], GREY) for c in cases]
    ax1.imshow([[0] * len(cases)], aspect="auto",
               cmap=ListedColormap(sub_colors))
    # draw subtype strip manually
    ax1.clear()
    for j, col in enumerate(sub_colors):
        ax1.axvspan(j, j + 1, color=col)
    ax1.set_xlim(0, len(cases)); ax1.set_yticks([]); ax1.set_xticks([])
    ax1.set_ylabel("PAM50", fontsize=8)
    ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=3)
    ax.set_yticks(range(len(top_genes)))
    ax.set_yticklabels([f"{g} ({freq.set_index('Hugo_Symbol').loc[g, 'pct']}%)"
                        for g in top_genes], fontsize=8)
    ax.set_xticks([]); ax.set_xlabel(f"{len(cases)} tumors ordered by PAM50 subtype")
    fig.suptitle("Oncoplot-style mutation matrix (teal missense, rust truncating, gold other)",
                 fontweight="bold", fontsize=11, x=0.01, ha="left", y=0.99)
    handles = [plt.Rectangle((0, 0), 1, 1, color=SUB_COLORS[s]) for s in SUBTYPES]
    fig.legend(handles, SUBTYPES, ncol=5, frameon=False, fontsize=8,
               loc="upper center", bbox_to_anchor=(0.5, 0.955))
    fig.subplots_adjust(top=0.86)
    fig.savefig(FIG / "oncoplot.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    return freq, n_cases, mut


def survival_analysis(clinical):
    # Imported here, not at module level, so the expression work and the
    # confounding check run without the survival stack installed.
    from lifelines import CoxPHFitter, KaplanMeierFitter
    from lifelines.statistics import logrank_test, multivariate_logrank_test

    surv = clinical[(clinical["os_days"].notna()) & (clinical["os_days"] > 0)].copy()
    kmf = KaplanMeierFitter()
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    medians = {}
    for st in SUBTYPES:
        g = surv[surv["pam50"] == st]
        if len(g) < 5:
            continue
        kmf.fit(g["os_days"] / 365.25, g["os_event"], label=f"{st} (n={len(g)})")
        kmf.plot_survival_function(ax=ax, color=SUB_COLORS[st], ci_show=False)
        medians[st] = float(kmf.median_survival_time_)
    lr = multivariate_logrank_test(surv["os_days"], surv["pam50"], surv["os_event"])
    ax.set_title("Overall survival by PAM50 subtype", loc="left", fontweight="bold")
    ax.set_xlabel("years"); ax.set_ylabel("survival probability")
    ax.text(0.98, 0.05, f"log-rank p = {lr.p_value:.2g}", transform=ax.transAxes,
            ha="right", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "km_pam50.png")

    er = surv[surv["er_status"].isin(["Positive", "Negative"])]
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    for lab, col in [("Positive", TEAL), ("Negative", RUST)]:
        g = er[er["er_status"] == lab]
        kmf.fit(g["os_days"] / 365.25, g["os_event"], label=f"ER {lab} (n={len(g)})")
        kmf.plot_survival_function(ax=ax, color=col, ci_show=False)
    a, b = er[er["er_status"] == "Positive"], er[er["er_status"] == "Negative"]
    lr_er = logrank_test(a["os_days"], b["os_days"], a["os_event"], b["os_event"])
    ax.set_title("Overall survival by ER status (IHC)", loc="left", fontweight="bold")
    ax.set_xlabel("years"); ax.set_ylabel("survival probability")
    ax.text(0.98, 0.05, f"log-rank p = {lr_er.p_value:.2g}", transform=ax.transAxes,
            ha="right", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "km_er.png")

    def stage_num(s):
        if pd.isna(s):
            return np.nan
        s = str(s).replace("Stage ", "").strip()
        return {"I": 1, "IA": 1, "IB": 1, "II": 2, "IIA": 2, "IIB": 2,
                "III": 3, "IIIA": 3, "IIIB": 3, "IIIC": 3, "IV": 4}.get(s, np.nan)
    cox_df = surv.copy()
    cox_df["age_years"] = cox_df["age_at_index"]
    cox_df["stage_num"] = cox_df["stage"].map(stage_num)
    cox_df = cox_df.dropna(subset=["age_years", "stage_num", "pam50"])
    X = pd.get_dummies(cox_df[["age_years", "stage_num", "pam50"]],
                       columns=["pam50"], drop_first=False, dtype=float)
    X = X.drop(columns=["pam50_LumA"])  # LumA reference
    X["os_days"] = cox_df["os_days"]; X["os_event"] = cox_df["os_event"]
    # 26 deaths across 195 cases: unpenalized subtype dummies separate
    # (monotone likelihood), so a small ridge penalizer is used and disclosed.
    cph = CoxPHFitter(penalizer=0.1)
    cph.fit(X, duration_col="os_days", event_col="os_event")
    hr = cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]]
    hr.columns = ["hr", "ci_low", "ci_high", "p_value"]
    hr = hr.round(3).reset_index().rename(columns={"covariate": "term"})
    hr.to_csv(TABLES / "cox_hr.csv", index=False)
    pd.DataFrame([{"subtype": k, "median_os_years": (round(v, 2) if np.isfinite(v) else None)}
                  for k, v in medians.items()]).to_csv(
        TABLES / "km_median_survival.csv", index=False)
    return {"n_survival": int(len(surv)), "deaths": int(surv["os_event"].sum()),
            "logrank_pam50_p": float(lr.p_value), "logrank_er_p": float(lr_er.p_value),
            "median_os_years": {k: (round(v, 2) if np.isfinite(v) else None)
                                for k, v in medians.items()},
            "cox_n": int(len(X)), "cox_hr": hr.to_dict("records")}


def expression_boxplots(tpm, meta, clinical):
    clin = clinical.set_index("case_id")
    tumors = meta[meta["sample_type"] == "Primary Tumor"].copy()
    tumors["pam50"] = tumors["case_id"].map(clin["pam50"])
    genes = ["ESR1", "ERBB2", "PGR"]
    fig, axes = plt.subplots(1, 3, figsize=(9.5, 3.8), sharey=True)
    stats = {}
    for ax, gene in zip(axes, genes):
        data = []
        for st in SUBTYPES:
            sids = tumors.loc[tumors["pam50"] == st, "sample_id"]
            vals = np.log2(tpm.loc[gene, sids].astype(float) + 1)
            data.append(vals)
            stats[f"{gene}_{st}_median_log2tpm"] = round(float(vals.median()), 2)
        bp = ax.boxplot(data, patch_artist=True, tick_labels=SUBTYPES, widths=0.6)
        for patch, st in zip(bp["boxes"], SUBTYPES):
            patch.set_facecolor(SUB_COLORS[st]); patch.set_alpha(0.75)
        ax.set_title(gene, fontweight="bold")
        ax.tick_params(axis="x", rotation=30, labelsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("log2(TPM+1)")
    fig.suptitle("Receptor gene expression by PAM50 subtype", fontweight="bold", x=0.02,
                 ha="left")
    save(fig, "subtype_expression.png")
    return stats


def cohort_summary(clinical, meta):
    rows = []
    for st in SUBTYPES:
        g = clinical[clinical["pam50"] == st]
        if len(g) == 0:
            continue
        rows.append({
            "subtype": st, "cases": len(g),
            "median_age": float(g["age_at_index"].median()),
            "deaths": int(g["os_event"].sum()),
            "er_positive_pct": round(100 * (g["er_status"] == "Positive").mean(), 1),
            "pr_positive_pct": round(100 * (g["pr_status"] == "Positive").mean(), 1),
            "her2_positive_pct": round(100 * (g["her2_status"] == "Positive").mean(), 1),
        })
    df = pd.DataFrame(rows)
    df.to_csv(TABLES / "cohort_summary.csv", index=False)
    return df


# --- is the tumour-vs-normal contrast confounded with tissue source site? ---
# The cohort's normals come from a handful of TCGA tissue source sites and its
# tumours from many, and some normals come from cases that also contributed a
# tumour. A ~sample_type model cannot tell a tumour effect from a site effect,
# so the same contrast is refitted two more ways and the three gene sets are
# compared. This step reads only files that are in the repository, so it runs
# from a clone: python analysis.py --confounding-check
BASE_DESIGN = "~sample_type"
SITE_DESIGN = "~tss + sample_type"
PAIR_DESIGN = "~case_id + sample_type"


def _fit(counts, metadata, design, sample_ids):
    sub = counts[sample_ids]
    dds = DeseqDataSet(counts=sub.T, metadata=metadata.loc[sample_ids],
                       design=design, quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["sample_type", "Primary Tumor",
                                      "Solid Tissue Normal"], quiet=True)
    stats.summary()
    res = (stats.results_df.reset_index().rename(columns={"index": "gene"})
           .dropna(subset=["padj"]))
    sig = res[(res["padj"] < 0.05) & (res["log2FoldChange"].abs() > 1)]
    return res, set(sig["gene"])


def confounding_check():
    counts = pd.read_csv(HERE / "data" / "counts_matrix.csv.gz", index_col=0)
    meta = pd.read_csv(TABLES / "sample_metadata.csv")
    meta["tss"] = meta["sample_id"].str.split("-").str[1]
    keep = (counts >= 10).sum(axis=1) >= max(5, int(0.1 * counts.shape[1]))
    counts = counts[keep]
    meta = meta.set_index("sample_id").loc[counts.columns]

    site = (meta.groupby(["tss", "sample_type"]).size().unstack(fill_value=0)
            .rename_axis(None, axis=1).reset_index()
            .sort_values("Solid Tissue Normal", ascending=False))
    site.to_csv(TABLES / "site_distribution.csv", index=False)

    both = meta.groupby("tss")["sample_type"].nunique()
    both = list(both[both == 2].index)
    site_ids = list(meta.index[meta["tss"].isin(both)])

    tumour = meta[meta["sample_type"] == "Primary Tumor"]
    normal = meta[meta["sample_type"] == "Solid Tissue Normal"]
    pairs = sorted(set(tumour["case_id"]) & set(normal["case_id"]))
    pair_ids = [meta.index[(meta["case_id"] == c) & (meta["sample_type"] == t)][0]
                for c in pairs for t in ("Primary Tumor", "Solid Tissue Normal")]

    _, base = _fit(counts, meta, BASE_DESIGN, list(meta.index))
    _, by_site = _fit(counts, meta, SITE_DESIGN, site_ids)
    _, by_pair = _fit(counts, meta, PAIR_DESIGN, pair_ids)

    rows = [
        {"model": "baseline", "design": BASE_DESIGN, "samples": len(meta),
         "significant": len(base), "kept_from_baseline": len(base),
         "new_vs_baseline": 0},
        {"model": "site-adjusted", "design": SITE_DESIGN, "samples": len(site_ids),
         "significant": len(by_site), "kept_from_baseline": len(base & by_site),
         "new_vs_baseline": len(by_site - base)},
        {"model": "matched pairs", "design": PAIR_DESIGN, "samples": len(pair_ids),
         "significant": len(by_pair), "kept_from_baseline": len(base & by_pair),
         "new_vs_baseline": len(by_pair - base)},
    ]
    comparison = pd.DataFrame(rows)
    comparison.to_csv(TABLES / "de_model_comparison.csv", index=False)
    robust = sorted(base & by_site & by_pair)
    pd.DataFrame({"gene": robust}).to_csv(TABLES / "de_robust_genes.csv", index=False)

    top_site = site.iloc[0]
    result = {
        "pairs": len(pairs),
        "sites_tumour": int(meta.loc[meta["sample_type"] == "Primary Tumor", "tss"].nunique()),
        "sites_normal": int(meta.loc[meta["sample_type"] == "Solid Tissue Normal", "tss"].nunique()),
        "largest_normal_site": str(top_site["tss"]),
        "largest_normal_site_pct_of_normals": round(
            100 * top_site["Solid Tissue Normal"] / len(normal), 1),
        "largest_normal_site_pct_of_tumours": round(
            100 * top_site["Primary Tumor"] / len(tumour), 1),
        "models": rows,
        "robust_genes": len(robust),
    }
    (HERE / "de_confounding.json").write_text(json.dumps(result, indent=1))
    print(json.dumps(result, indent=1))
    return result


def main():
    clinical = pd.read_csv(RAW / "clinical_cohort.csv")
    tman = pd.read_csv(RAW / "star_manifest_selected_tumor.csv")
    nman = pd.read_csv(RAW / "star_manifest_selected_normal.csv")
    mman = pd.read_csv(RAW / "maf_manifest_selected.csv")
    manifest = pd.concat([tman, nman], ignore_index=True)
    counts, tpm, meta = load_star(manifest)
    counts.to_csv(HERE / "data" / "counts_matrix.csv.gz", compression="gzip")
    tpm.to_csv(HERE / "data" / "tpm_matrix.csv.gz", compression="gzip")
    meta.to_csv(TABLES / "sample_metadata.csv", index=False)
    print("counts matrix:", counts.shape)

    cohort = cohort_summary(clinical, meta)
    res, sig = de_analysis(counts, meta)
    freq, n_mut_cases, mut = mutation_analysis(mman, clinical)
    surv = survival_analysis(clinical)
    expr = expression_boxplots(tpm, meta, clinical)

    fidx = freq.set_index("Hugo_Symbol")["pct"]
    summary = {
        "cohort_cases": int(len(clinical)),
        "tumor_samples": int((meta["sample_type"] == "Primary Tumor").sum()),
        "normal_samples": int((meta["sample_type"] == "Solid Tissue Normal").sum()),
        "genes_in_matrix": int(counts.shape[0]),
        "subtype_counts": clinical["pam50"].value_counts().to_dict(),
        "de_significant": int(len(sig)),
        "de_up": int((sig["log2FoldChange"] > 1).sum()),
        "de_down": int((sig["log2FoldChange"] < -1).sum()),
        "de_top_up": sig.sort_values("log2FoldChange", ascending=False)
            .head(5)[["gene", "log2FoldChange"]].round(2).to_dict("records"),
        "de_top_down": sig.sort_values("log2FoldChange")
            .head(5)[["gene", "log2FoldChange"]].round(2).to_dict("records"),
        "mutation_cases": int(n_mut_cases),
        "mutation_pct": {g: float(fidx.get(g, 0)) for g in
                         ["TP53", "PIK3CA", "GATA3", "CDH1", "MAP3K1", "KMT2C"]},
        "median_mutations_per_tumor": float(
            mut.groupby("case_id").size().median()),
        "survival": surv,
        "expression_medians": expr,
        "cohort_table": cohort.to_dict("records"),
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps({k: v for k, v in summary.items()
                      if k not in ("survival", "cohort_table")}, indent=1, default=str))
    print("logrank PAM50 p:", surv["logrank_pam50_p"], "| ER p:", surv["logrank_er_p"])
    print(pd.DataFrame(surv["cox_hr"]).to_string(index=False))


if __name__ == "__main__":
    import sys
    if "--confounding-check" in sys.argv:
        confounding_check()
    else:
        main()
