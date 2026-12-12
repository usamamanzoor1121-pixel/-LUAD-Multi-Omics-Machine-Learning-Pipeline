"""Query the GDC for the TCGA-LUAD file manifests and the clinical case table.

Retrieves, for the TCGA-LUAD project:
  * case-level clinical records (demographics, diagnoses, exposures, follow-up);
  * file manifests for RNA sequencing (STAR-Counts), masked somatic mutation
    calls (MAF, open access, one file per aliquot) and DNA methylation
    (Illumina HM450, SeSAMe beta values).

Nothing is downloaded here except metadata: the output is the list of file
identifiers that defines the cohort. Those lists are the provenance record for
every downstream step and are kept under version control, so a reader can see
exactly which GDC files the study used without re-querying a moving API.

Run first.

Outputs  data/manifests/clinical_cases.csv
         data/manifests/manifest_rnaseq.csv
         data/manifests/manifest_mutations.csv
         data/manifests/manifest_methylation.csv
"""
import json
import time
import requests
import pandas as pd
from pathlib import Path

BASE = "https://api.gdc.cancer.gov"
OUT_RAW = Path(__file__).resolve().parents[2] / "data" / "manifests"
PROJECT = "TCGA-LUAD"

session = requests.Session()
session.headers.update({"User-Agent": "tcga-luad-real-pipeline/1.0"})


def gdc_get_all(endpoint, filters, fields, page_size=500):
    """Paginate through a GDC endpoint and return all hits."""
    all_hits = []
    frm = 0
    while True:
        params = {
            "filters": json.dumps(filters),
            "fields": fields,
            "format": "JSON",
            "size": str(page_size),
            "from": str(frm),
        }
        r = session.get(f"{BASE}/{endpoint}", params=params, timeout=60)
        r.raise_for_status()
        data = r.json()["data"]
        hits = data["hits"]
        all_hits.extend(hits)
        total = data["pagination"]["total"]
        frm += page_size
        if frm >= total:
            break
        time.sleep(0.2)
    return all_hits


# ─────────────────────────────────────────────────────────────────────────
# 1. CASE-LEVEL CLINICAL METADATA
# ─────────────────────────────────────────────────────────────────────────
print("Fetching case-level clinical metadata ...")
case_fields = ",".join([
    "case_id", "submitter_id",
    "demographic.gender", "demographic.race", "demographic.ethnicity",
    "demographic.vital_status", "demographic.days_to_death",
    "demographic.age_at_index",
    "diagnoses.age_at_diagnosis", "diagnoses.ajcc_pathologic_stage",
    "diagnoses.ajcc_pathologic_t", "diagnoses.ajcc_pathologic_n",
    "diagnoses.ajcc_pathologic_m", "diagnoses.primary_diagnosis",
    "diagnoses.tumor_grade", "diagnoses.prior_malignancy",
    "diagnoses.days_to_last_follow_up",
    "exposures.pack_years_smoked", "exposures.cigarettes_per_day",
    "exposures.tobacco_smoking_status",
    "follow_ups.days_to_follow_up",
])
case_filter = {"op": "in", "content": {"field": "project.project_id", "value": [PROJECT]}}
cases = gdc_get_all("cases", case_filter, case_fields)
with open(OUT_RAW / "clinical_cases_raw.json", "w") as f:
    json.dump(cases, f, indent=1)
print(f"  -> {len(cases)} cases saved to clinical_cases_raw.json")


def flatten_case(c):
    demo = c.get("demographic", {}) or {}
    diag = (c.get("diagnoses") or [{}])[0]
    exp = (c.get("exposures") or [{}])[0]
    # days_to_last_follow_up on the diagnosis record is frequently null for
    # living patients; GDC more often populates it per follow_ups record.
    # Take the maximum known follow-up time across both sources.
    fu_candidates = [diag.get("days_to_last_follow_up")]
    for fu in (c.get("follow_ups") or []):
        fu_candidates.append(fu.get("days_to_follow_up"))
    fu_candidates = [v for v in fu_candidates if v is not None]
    best_follow_up = max(fu_candidates) if fu_candidates else None
    return {
        "case_id": c.get("case_id"),
        "submitter_id": c.get("submitter_id"),
        "gender": demo.get("gender"),
        "race": demo.get("race"),
        "ethnicity": demo.get("ethnicity"),
        "vital_status": demo.get("vital_status"),
        "days_to_death": demo.get("days_to_death"),
        "age_at_index": demo.get("age_at_index"),
        "ajcc_pathologic_stage": diag.get("ajcc_pathologic_stage"),
        "ajcc_pathologic_t": diag.get("ajcc_pathologic_t"),
        "ajcc_pathologic_n": diag.get("ajcc_pathologic_n"),
        "ajcc_pathologic_m": diag.get("ajcc_pathologic_m"),
        "primary_diagnosis": diag.get("primary_diagnosis"),
        "tumor_grade": diag.get("tumor_grade"),
        "prior_malignancy": diag.get("prior_malignancy"),
        "days_to_last_follow_up": best_follow_up,
        "pack_years_smoked": exp.get("pack_years_smoked"),
        "cigarettes_per_day": exp.get("cigarettes_per_day"),
        "tobacco_smoking_status": exp.get("tobacco_smoking_status"),
    }


clin_df = pd.DataFrame([flatten_case(c) for c in cases])
clin_df.to_csv(OUT_RAW / "clinical_cases.csv", index=False)
print(f"  -> clinical_cases.csv ({clin_df.shape[0]} rows x {clin_df.shape[1]} cols)")


# ─────────────────────────────────────────────────────────────────────────
# 2. FILE MANIFESTS (RNA-Seq, MAF, Methylation) with sample-level mapping
# ─────────────────────────────────────────────────────────────────────────
file_fields = ",".join([
    "file_id", "file_name", "file_size", "md5sum", "data_type",
    "experimental_strategy", "analysis.workflow_type",
    "cases.case_id", "cases.submitter_id",
    "cases.samples.sample_type", "cases.samples.submitter_id",
    "cases.samples.sample_type_id",
])


def build_manifest(name, filters):
    print(f"Fetching file manifest: {name} ...")
    hits = gdc_get_all("files", filters, file_fields)
    rows = []
    for h in hits:
        cases_ = h.get("cases", [{}])
        for c in cases_:
            samples = c.get("samples", [{}]) or [{}]
            for s in samples:
                rows.append({
                    "file_id": h.get("file_id"),
                    "file_name": h.get("file_name"),
                    "file_size": h.get("file_size"),
                    "md5sum": h.get("md5sum"),
                    "data_type": h.get("data_type"),
                    "experimental_strategy": h.get("experimental_strategy"),
                    "workflow_type": (h.get("analysis") or {}).get("workflow_type"),
                    "case_id": c.get("case_id"),
                    "case_submitter_id": c.get("submitter_id"),
                    "sample_type": s.get("sample_type"),
                    "sample_submitter_id": s.get("submitter_id"),
                })
    df = pd.DataFrame(rows)
    out = OUT_RAW / f"manifest_{name}.csv"
    df.to_csv(out, index=False)
    print(f"  -> {out.name}: {df.shape[0]} rows ({df.file_id.nunique()} unique files, "
          f"{df.file_size.drop_duplicates().sum()/1e9:.2f} GB)")
    print(f"     sample_type breakdown:\n{df.drop_duplicates('file_id')['sample_type'].value_counts()}")
    return df


rnaseq_filters = {"op": "and", "content": [
    {"op": "in", "content": {"field": "cases.project.project_id", "value": [PROJECT]}},
    {"op": "in", "content": {"field": "files.data_category", "value": ["Transcriptome Profiling"]}},
    {"op": "in", "content": {"field": "files.data_type", "value": ["Gene Expression Quantification"]}},
    {"op": "in", "content": {"field": "files.analysis.workflow_type", "value": ["STAR - Counts"]}},
]}
build_manifest("rnaseq", rnaseq_filters)

maf_filters = {"op": "and", "content": [
    {"op": "in", "content": {"field": "cases.project.project_id", "value": [PROJECT]}},
    {"op": "in", "content": {"field": "files.data_category", "value": ["Simple Nucleotide Variation"]}},
    {"op": "in", "content": {"field": "files.data_type", "value": ["Masked Somatic Mutation"]}},
    {"op": "in", "content": {"field": "files.access", "value": ["open"]}},
]}
build_manifest("mutations", maf_filters)

meth_filters = {"op": "and", "content": [
    {"op": "in", "content": {"field": "cases.project.project_id", "value": [PROJECT]}},
    {"op": "in", "content": {"field": "files.data_category", "value": ["DNA Methylation"]}},
    {"op": "in", "content": {"field": "files.platform", "value": ["Illumina Human Methylation 450"]}},
    {"op": "in", "content": {"field": "files.data_type", "value": ["Methylation Beta Value"]}},
]}
build_manifest("methylation", meth_filters)

print("\n✅ Step 1a complete — manifests and clinical metadata saved to data/raw/")
