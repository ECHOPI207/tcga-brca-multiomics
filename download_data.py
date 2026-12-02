"""Download TCGA-BRCA open-access data for the multi-omics portfolio project.

Sources (all open access, no token):
- GDC API https://api.gdc.cancer.gov — case clinical data, STAR gene-count
  files (Transcriptome Profiling), masked somatic mutation MAF files.
- UCSC Xena TCGA hub clinical matrix — PAM50 subtype calls and ER/PR/HER2
  status (not exposed by the GDC case API), merged on case submitter id.

Sampling (documented, deterministic): tumor cases with clinical survival and
a PAM50 call are stratified by subtype, up to 40 per subtype (seeded shuffle,
seed 42); solid-tissue-normal samples up to 50. Expression files are
downloaded for sampled cases only; MAFs for sampled tumor cases.
"""
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).parent
RAW = HERE / "data" / "raw"
(RAW / "star").mkdir(parents=True, exist_ok=True)
(RAW / "maf").mkdir(parents=True, exist_ok=True)
API = "https://api.gdc.cancer.gov"
CBIO_PATIENT = ("https://media.githubusercontent.com/media/cBioPortal/datahub/"
                "master/public/brca_tcga_pan_can_atlas_2018/data_clinical_patient.txt")
CBIO_SAMPLE = ("https://media.githubusercontent.com/media/cBioPortal/datahub/"
               "master/public/brca_tcga/data_clinical_patient.txt")
SEED = 42
PER_SUBTYPE = 40
MAX_NORMALS = 50

session = requests.Session()


def gdc_get(path, params, tries=5):
    for i in range(tries):
        try:
            r = session.get(f"{API}{path}", params=params, timeout=120)
            r.raise_for_status()
            return r.json()
        except Exception as e:  # noqa: BLE001
            print(f"retry {i}: {type(e).__name__}")
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"GDC GET failed: {path}")


def fetch_cases():
    fields = ",".join([
        "submitter_id", "demographic.age_at_index", "demographic.gender",
        "demographic.race", "demographic.vital_status",
        "demographic.days_to_death", "diagnoses.age_at_diagnosis",
        "diagnoses.ajcc_pathologic_stage", "diagnoses.days_to_last_follow_up",
        "diagnoses.vital_status", "diagnoses.primary_diagnosis",
        "diagnoses.tumor_grade", "diagnoses.morphology",
        "follow_ups.days_to_follow_up"])
    filt = {"op": "in", "content": {"field": "project.project_id",
                                    "value": ["TCGA-BRCA"]}}
    res = gdc_get("/cases", {"filters": json.dumps(filt), "size": 1200,
                             "fields": fields, "format": "JSON",
                             "expand": "diagnoses,follow_ups,demographic"})
    rows = []
    for h in res["data"]["hits"]:
        demo = h.get("demographic", {})
        diags = h.get("diagnoses") or [{}]
        diag = max(diags, key=lambda d: (d.get("days_to_last_follow_up") or 0))
        fu_days = [f.get("days_to_follow_up") for f in (h.get("follow_ups") or [])
                   if f.get("days_to_follow_up") is not None]
        last_fu = max([d.get("days_to_last_follow_up") or 0 for d in diags]
                      + fu_days + [0]) or None
        rows.append({
            "case_id": h["submitter_id"],
            "age_at_index": demo.get("age_at_index"),
            "gender": demo.get("gender"), "race": demo.get("race"),
            "vital_status": demo.get("vital_status") or diag.get("vital_status"),
            "days_to_death": demo.get("days_to_death"),
            "age_at_diagnosis_days": diag.get("age_at_diagnosis"),
            "stage": diag.get("ajcc_pathologic_stage"),
            "days_to_last_follow_up": last_fu,
            "primary_diagnosis": diag.get("primary_diagnosis"),
            "tumor_grade": diag.get("tumor_grade"),
        })
    return pd.DataFrame(rows)


def fetch_files(data_type, extra_filters):
    filt = {"op": "and", "content": [
        {"op": "in", "content": {"field": "cases.project.project_id",
                                 "value": ["TCGA-BRCA"]}},
        {"op": "in", "content": {"field": "data_type", "value": [data_type]}},
        {"op": "in", "content": {"field": "access", "value": ["open"]}},
        *extra_filters]}
    fields = ("file_id,file_name,file_size,cases.submitter_id,"
              "cases.samples.sample_type,cases.samples.submitter_id")
    res = gdc_get("/files", {"filters": json.dumps(filt), "size": 3000,
                             "fields": fields, "format": "JSON"})
    rows = []
    for h in res["data"]["hits"]:
        case = h["cases"][0]
        sample = (case.get("samples") or [{}])[0]
        rows.append({"file_id": h["file_id"], "file_name": h["file_name"],
                     "file_size": h["file_size"], "case_id": case["submitter_id"],
                     "sample_id": sample.get("submitter_id"),
                     "sample_type": sample.get("sample_type")})
    return pd.DataFrame(rows)


def fetch_xena_clinical():
    """PAM50 subtype + ER/PR/HER2 from the TCGA PanCancer Atlas clinical
    files mirrored in the cBioPortal datahub (open). GDC's case API does not
    expose PAM50 calls or IHC receptor status."""
    r = session.get(CBIO_PATIENT, timeout=180)
    r.raise_for_status()
    (RAW / "cbio_clinical_patient.txt").write_bytes(r.content)
    pat = pd.read_csv(RAW / "cbio_clinical_patient.txt", sep="\t", comment="#",
                      low_memory=False)
    out = pd.DataFrame({"case_id": pat["PATIENT_ID"],
                        "pam50": pat["SUBTYPE"].str.replace("BRCA_", "", regex=False)})
    # ER/PR/HER2 IHC from the TCGA-BRCA clinical supplement (brca_tcga study)
    r = session.get(CBIO_SAMPLE, timeout=180)
    r.raise_for_status()
    (RAW / "cbio_brca_tcga_patient.txt").write_bytes(r.content)
    smp = pd.read_csv(RAW / "cbio_brca_tcga_patient.txt", sep="\t", comment="#",
                      low_memory=False)
    smp["case_id"] = smp["PATIENT_ID"]
    smp = smp.drop_duplicates("case_id")
    for src, dst in [("ER_STATUS_BY_IHC", "er_status"),
                     ("PR_STATUS_BY_IHC", "pr_status"),
                     ("IHC_HER2", "her2_status")]:
        vals = smp[src].replace({"[Not Available]": None, "[Not Applicable]": None,
                                 "Indeterminate": None})
        out = out.merge(pd.DataFrame({"case_id": smp["case_id"], dst: vals}),
                        on="case_id", how="left")
    return out.drop_duplicates("case_id")


def download_one(args):
    file_id, dest = args
    if dest.exists() and dest.stat().st_size > 1000:
        return str(dest)
    for i in range(5):
        try:
            r = session.get(f"{API}/data/{file_id}", timeout=300)
            r.raise_for_status()
            dest.write_bytes(r.content)
            return str(dest)
        except Exception:  # noqa: BLE001
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"download failed {file_id}")


def seeded_order(ids):
    return sorted(ids, key=lambda s: hashlib.md5(f"{SEED}-{s}".encode()).hexdigest())


def main():
    cases = fetch_cases()
    print("cases:", len(cases))
    xena = fetch_xena_clinical()
    print("xena rows:", len(xena), "pam50 counts:",
          xena["pam50"].value_counts(dropna=False).to_dict())
    clinical = cases.merge(xena, on="case_id", how="left")
    clinical["os_days"] = clinical["days_to_death"].fillna(
        clinical["days_to_last_follow_up"])
    clinical["os_event"] = (clinical["vital_status"] == "Dead").astype(int)
    clinical.to_csv(RAW / "clinical_all_cases.csv", index=False)

    star = fetch_files("Gene Expression Quantification", [
        {"op": "in", "content": {"field": "analysis.workflow_type",
                                 "value": ["STAR - Counts"]}}])
    maf = fetch_files("Masked Somatic Mutation", [])
    star.to_csv(RAW / "star_manifest_all.csv", index=False)
    maf.to_csv(RAW / "maf_manifest_all.csv", index=False)
    print("STAR files:", len(star), star["sample_type"].value_counts().to_dict())
    print("MAF files:", len(maf))

    tumors = star[star["sample_type"] == "Primary Tumor"].copy()
    normals = star[star["sample_type"] == "Solid Tissue Normal"].copy()
    tumors = tumors.sort_values("file_size").drop_duplicates("case_id")
    normals = normals.sort_values("file_size").drop_duplicates("case_id")
    elig = clinical[(clinical["os_days"].notna()) & (clinical["pam50"].notna())]
    selected = []
    for subtype, g in elig.groupby("pam50"):
        pool = [c for c in seeded_order(g["case_id"]) if c in set(tumors["case_id"])]
        take = pool[:PER_SUBTYPE]
        selected += take
        print(subtype, "eligible", len(pool), "selected", len(take))
    sel_tumors = tumors[tumors["case_id"].isin(selected)]
    sel_normals = normals.iloc[:0]
    norm_pool = seeded_order(normals["case_id"].tolist())[:MAX_NORMALS]
    sel_normals = normals[normals["case_id"].isin(norm_pool)]
    sel_maf = maf[maf["case_id"].isin(selected)].drop_duplicates("case_id")
    print("selected tumors:", len(sel_tumors), "normals:", len(sel_normals),
          "MAFs:", len(sel_maf))

    jobs = [(r.file_id, RAW / "star" / r.file_name) for r in sel_tumors.itertuples()]
    jobs += [(r.file_id, RAW / "star" / r.file_name) for r in sel_normals.itertuples()]
    with ThreadPoolExecutor(max_workers=6) as ex:
        list(ex.map(download_one, jobs))
    print("STAR downloaded:", len(jobs))
    jobs = [(r.file_id, RAW / "maf" / r.file_name) for r in sel_maf.itertuples()]
    with ThreadPoolExecutor(max_workers=6) as ex:
        list(ex.map(download_one, jobs))
    print("MAF downloaded:", len(jobs))

    sel_tumors.to_csv(RAW / "star_manifest_selected_tumor.csv", index=False)
    sel_normals.to_csv(RAW / "star_manifest_selected_normal.csv", index=False)
    sel_maf.to_csv(RAW / "maf_manifest_selected.csv", index=False)
    cohort = clinical[clinical["case_id"].isin(selected)].copy()
    cohort.to_csv(RAW / "clinical_cohort.csv", index=False)
    meta = {"gdc_cases_total": int(len(cases)), "star_files_total": int(len(star)),
            "maf_files_total": int(len(maf)),
            "selected_tumors": int(len(sel_tumors)),
            "selected_normals": int(len(sel_normals)),
            "selected_mafs": int(len(sel_maf)),
            "sampling": f"PAM50-stratified, up to {PER_SUBTYPE}/subtype, seeded shuffle seed={SEED}; normals up to {MAX_NORMALS}",
            "sources": ["GDC API (clinical, STAR counts, masked MAF)",
                        "TCGA PanCancer Atlas clinical files via cBioPortal datahub (PAM50 SUBTYPE, ER/PR/HER2 IHC)"]}
    (RAW / "download_meta.json").write_text(json.dumps(meta, indent=1))
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
