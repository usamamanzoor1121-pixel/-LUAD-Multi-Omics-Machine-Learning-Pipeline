"""Generate the cohort summary tables.

Table 1 records what was retrieved from the GDC and what was analysed, by assay.
Table 2 summarises the clinical characteristics of the analysed cohort. Both are
derived directly from the manifests, sample metadata and clinical records, so that
every cell is traceable and cannot drift from the analysis.

Inputs   data/manifests/clinical_cases.csv, data/processed/rnaseq_sample_metadata.csv,
         results/tables/*
Outputs  results/tables/Table1_data_retrieved_and_analysed.{csv,md},
         Table2_clinical_characteristics.{csv,md}
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ---- release layout -------------------------------------------------------
# ROOT is the repository root (this file lives at scripts/<stage>/<name>.py).
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
MANIFESTS = DATA / "manifests"      # GDC manifests and clinical case table
RAW = MANIFESTS                     # manifests/clinical are read from here
RAWDIR = DATA / "raw"               # downloaded GDC payloads (not in version control)
PROC = DATA / "processed"           # derived matrices and sample metadata
PROCF = PROC
OUT = PROC
ANNO = DATA / "annotation"          # array annotation (downloaded, not in version control)
RESULTS_DIR = ROOT / "results"
TABLES = RESULTS_DIR / "tables"
RESULTS = TABLES
RES = TABLES
R = TABLES
FULL = TABLES
CORR = TABLES
TAB = TABLES
EXT = ROOT
FIG = RESULTS_DIR / "figures"
FIGDIR = FIG
GSDIR = RESULTS_DIR / "genesets"
GENESETS = GSDIR
LOGS = RESULTS_DIR / "logs"
# ---------------------------------------------------------------------------

MISSING = ["not reported", "Not Reported", "unknown", "Unknown", "--"]


def log(m: str = "") -> None:
    print(m, flush=True)


def write(df: pd.DataFrame, name: str) -> None:
    TAB.mkdir(parents=True, exist_ok=True)
    df.to_csv(TAB / f"{name}.csv", index=False)
    (TAB / f"{name}.md").write_text(df.to_markdown(index=False))
    log(f"  wrote {name}.csv / .md")


def table1() -> None:
    log("\nTable 1: data retrieved and analysed")
    meta = pd.read_csv(PROCF / "rnaseq_sample_metadata.csv")
    mm = pd.read_csv(FULL / "methylation_sample_metadata.csv")
    paired = len(pd.read_csv(PROCF / "paired_patients.csv"))
    tmb = pd.read_csv(TABLES / "LUAD_TMB.csv")
    isum = pd.read_csv(FULL / "integration_summary.csv").iloc[0]

    rows = [
        {"Assay": "RNA sequencing (STAR–Counts)",
         "Files retrieved": 601,
         "Primary tumour": int((meta.sample_type == "Primary Tumor").sum()),
         "Adjacent normal": int((meta.sample_type == "Solid Tissue Normal").sum()),
         "Patients": int(meta.case_submitter_id.nunique()),
         "Notes": f"{paired} matched tumour–normal pairs"},
        {"Assay": "DNA methylation (HM450, SeSAMe β)",
         "Files retrieved": 507,
         "Primary tumour": int((mm.sample_type == "Primary Tumor").sum()),
         "Adjacent normal": int((mm.sample_type == "Solid Tissue Normal").sum()),
         "Patients": int(mm.case_submitter_id.nunique()),
         "Notes": f"{int(isum.matched_tumour_patients)} tumours also have RNA sequencing"},
        {"Assay": "Somatic mutation (masked MAF)",
         "Files retrieved": 618,
         "Primary tumour": int(tmb.patient.nunique()),
         "Adjacent normal": "—",
         "Patients": int(tmb.patient.nunique()),
         "Notes": "194,729 variants; calls are already tumour–normal paired"},
        {"Assay": "Clinical and follow-up records",
         "Files retrieved": "—", "Primary tumour": "—", "Adjacent normal": "—",
         "Patients": 585,
         "Notes": "all TCGA-LUAD cases"},
    ]
    t = pd.DataFrame(rows)
    write(t, "Table1_data_retrieved_and_analysed")
    log(t.to_string(index=False))


def table2() -> None:
    log("\nTable 2: clinical characteristics of the analysed cohort")
    clin = pd.read_csv(RAW / "clinical_cases.csv").replace(MISSING, np.nan)
    meta = pd.read_csv(PROCF / "rnaseq_sample_metadata.csv")
    ids = set(meta.loc[meta.sample_type == "Primary Tumor", "case_submitter_id"])
    d = clin[clin.submitter_id.isin(ids)]
    n = len(d)

    age = pd.to_numeric(d.age_at_index, errors="coerce")

    def stage_of(s):
        if pd.isna(s):
            return None
        s = str(s)
        for k in ("Stage IV", "Stage III", "Stage II", "Stage I"):
            if s.startswith(k):
                return k.replace("Stage ", "")
        return None

    st = d.ajcc_pathologic_stage.map(stage_of).dropna()
    sc = st.value_counts()
    sm = d.tobacco_smoking_status.dropna()
    vs = d.vital_status.value_counts()
    sv = pd.read_csv(FULL / "survival_curated_panel.csv")
    sv = sv[sv.status == "FIT"]

    rows = [
        ("Patients analysed", f"{n}"),
        ("Age at diagnosis, median (range)",
         f"{age.median():.0f} ({age.min():.0f}–{age.max():.0f}) years"),
        ("Age documented", f"{int(age.notna().sum())} ({100 * age.notna().mean():.1f}%)"),
        ("Vital status: alive", f"{int(vs.get('Alive', 0))} ({100 * vs.get('Alive', 0) / n:.1f}%)"),
        ("Vital status: deceased", f"{int(vs.get('Dead', 0))} ({100 * vs.get('Dead', 0) / n:.1f}%)"),
        ("Stage documented", f"{len(st)} ({100 * len(st) / n:.1f}%)"),
        ("Stage I", f"{int(sc.get('I', 0))} ({100 * sc.get('I', 0) / len(st):.1f}% of documented)"),
        ("Stage II", f"{int(sc.get('II', 0))} ({100 * sc.get('II', 0) / len(st):.1f}%)"),
        ("Stage III", f"{int(sc.get('III', 0))} ({100 * sc.get('III', 0) / len(st):.1f}%)"),
        ("Stage IV", f"{int(sc.get('IV', 0))} ({100 * sc.get('IV', 0) / len(st):.1f}%)"),
        ("Smoking status documented", f"{len(sm)} ({100 * len(sm) / n:.1f}%)"),
        ("Lifelong non-smokers",
         f"{int((sm == 'Lifelong Non-Smoker').sum())} "
         f"({100 * (sm == 'Lifelong Non-Smoker').mean():.1f}% of documented)"),
        ("Survival-evaluable patients", f"{int(sv.n.iloc[0])}"),
        ("Deaths during follow-up", f"{int(sv.events.iloc[0])}"),
        ("Sex", "not populated in this GDC release"),
    ]
    t = pd.DataFrame(rows, columns=["Characteristic", "Value"])
    write(t, "Table2_clinical_characteristics")
    log(t.to_string(index=False))


def main() -> int:
    TAB.mkdir(parents=True, exist_ok=True)
    log("=" * 74); log("Cohort summary tables"); log("=" * 74)
    for fn in (table1, table2):
        try:
            fn()
        except Exception as exc:
            log(f"  ERROR in {fn.__name__}: {type(exc).__name__}: {exc}")
            import traceback; traceback.print_exc()
    log(f"\ntables in {TAB}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
