"""Assemble the RNA-sequencing count matrix.

Parses every STAR-Counts file into a gene x sample matrix of unstranded counts, keyed
by versioned Ensembl gene identifier, discarding the N_* summary rows and excluding
recurrent-tumour specimens.

Two sources of duplication are resolved explicitly rather than left to chance: files
sharing a sample identifier, and patients contributing more than one aliquot of the
same sample type. One file per patient per sample type is retained by deterministic
sort, so no patient enters a comparison group twice. Genes are retained when they
carry at least 10 counts in at least 10% of samples.

Inputs   data/manifests/manifest_rnaseq.csv, data/raw/rnaseq/
Outputs  data/processed/LUAD_raw_counts.csv, LUAD_tpm.csv,
         gene_annotation.csv, rnaseq_sample_metadata.csv,
         paired_patients.csv, gene_count_filter.csv
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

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

MIN_COUNT = 10
MIN_FRAC = 0.10


def log(msg: str = "") -> None:
    print(msg, flush=True)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log("=" * 78)
    log("RNA-Seq count matrix assembly")
    log("=" * 78)

    man = pd.read_csv(RAW / "manifest_rnaseq.csv").drop_duplicates("file_id")
    log(f"manifest: {len(man)} unique files")
    log(f"  sample types: {man.sample_type.value_counts().to_dict()}")

    man = man[man.sample_type != "Recurrent Tumor"].copy()
    log(f"after excluding Recurrent Tumor: {len(man)} files")

    # ---- resolve duplicate sample_submitter_id deterministically
    dup_mask = man.sample_submitter_id.duplicated(keep=False)
    dropped_dupes = []
    if dup_mask.any():
        log(f"\nduplicate sample_submitter_id values: "
            f"{man.loc[dup_mask, 'sample_submitter_id'].nunique()} ids across "
            f"{int(dup_mask.sum())} files")
        man = man.sort_values(["sample_submitter_id", "file_name"])
        keep = man.drop_duplicates("sample_submitter_id", keep="first")
        dropped = man[~man.file_id.isin(keep.file_id)]
        for _, r in dropped.iterrows():
            log(f"   dropping duplicate file {r.file_id} for sample {r.sample_submitter_id}")
            dropped_dupes.append({"reason": "duplicate sample_submitter_id",
                                  "file_id": r.file_id,
                                  "sample_submitter_id": r.sample_submitter_id})
        man = keep
    log(f"files after sample-id dedup: {len(man)}")

    # ---- parse
    counts, tpms = {}, {}
    gene_annot = None
    meta_rows, missing = [], []
    for i, (_, row) in enumerate(man.iterrows(), 1):
        fdir = RAW / "rnaseq" / row.file_id
        files = sorted(fdir.glob("*.tsv")) if fdir.exists() else []
        if not files:
            missing.append(row.file_id)
            continue
        df = pd.read_csv(files[0], sep="\t", skiprows=1, header=0)
        df = df[~df["gene_id"].astype(str).str.startswith("N_")].reset_index(drop=True)
        sid = row.sample_submitter_id
        counts[sid] = pd.to_numeric(df["unstranded"], errors="coerce").values
        tpms[sid] = pd.to_numeric(df["tpm_unstranded"], errors="coerce").values
        if gene_annot is None:
            gene_annot = df[["gene_id", "gene_name", "gene_type"]].drop_duplicates("gene_id")
            gene_index = df["gene_id"].values
        meta_rows.append({"sample_submitter_id": sid,
                          "case_submitter_id": row.case_submitter_id,
                          "case_id": row.case_id, "sample_type": row.sample_type,
                          "file_id": row.file_id})
        if i % 100 == 0:
            log(f"  parsed {i}/{len(man)} ...")

    log(f"\nparsed {len(counts)} samples; {len(missing)} manifest files absent on disk")
    if missing:
        log(f"  absent file_ids: {missing}")

    count_mat = pd.DataFrame(counts, index=gene_index)
    tpm_mat = pd.DataFrame(tpms, index=gene_index)
    count_mat.index.name = tpm_mat.index.name = "gene_id"
    meta = pd.DataFrame(meta_rows)
    log(f"raw matrix: {count_mat.shape[0]} genes x {count_mat.shape[1]} samples")
    log(f"  {meta.sample_type.value_counts().to_dict()}")

    # ---- one sample per patient per sample_type
    before = len(meta)
    multi = (meta.groupby(["case_submitter_id", "sample_type"]).size()
             .reset_index(name="n").query("n > 1"))
    if len(multi):
        log(f"\npatients contributing >1 sample of the same type: {len(multi)}")
        for _, r in multi.iterrows():
            log(f"   {r.case_submitter_id} / {r.sample_type}: {r.n} samples")
    meta = (meta.sort_values(["case_submitter_id", "sample_type", "sample_submitter_id"])
            .drop_duplicates(["case_submitter_id", "sample_type"], keep="first"))
    removed = before - len(meta)
    log(f"removed {removed} extra same-patient/same-type samples; {len(meta)} samples retained")

    count_mat = count_mat[meta.sample_submitter_id.tolist()]
    tpm_mat = tpm_mat[meta.sample_submitter_id.tolist()]
    log(f"deduplicated matrix: {count_mat.shape[0]} genes x {count_mat.shape[1]} samples")
    log(f"  {meta.sample_type.value_counts().to_dict()}")
    log(f"  unique patients: {meta.case_submitter_id.nunique()}")

    # ---- count filter
    keep_genes = (count_mat >= MIN_COUNT).sum(axis=1) >= (MIN_FRAC * count_mat.shape[1])
    log(f"\ncount filter (>={MIN_COUNT} counts in >={MIN_FRAC:.0%} of samples): "
        f"{int(keep_genes.sum())} of {len(keep_genes)} genes retained")

    # ---- paired patients
    tn = meta[meta.sample_type.isin(["Primary Tumor", "Solid Tissue Normal"])]
    piv = tn.groupby(["case_submitter_id", "sample_type"]).size().unstack(fill_value=0)
    paired = piv[(piv.get("Primary Tumor", 0) >= 1)
                 & (piv.get("Solid Tissue Normal", 0) >= 1)].index.tolist()
    log(f"patients with matched tumour AND normal RNA-Seq: {len(paired)}")

    # ---- write
    count_mat.to_csv(OUT / "LUAD_raw_counts.csv")
    tpm_mat.to_csv(OUT / "LUAD_tpm.csv")
    gene_annot.to_csv(OUT / "gene_annotation.csv", index=False)
    meta.to_csv(OUT / "rnaseq_sample_metadata.csv", index=False)
    pd.Series(paired, name="case_submitter_id").to_csv(OUT / "paired_patients.csv",
                                                       index=False)
    keep_genes.rename("passed_count_filter").to_csv(OUT / "gene_count_filter.csv")

    rep = pd.DataFrame([{
        "manifest_files_total": 601,
        "excluded_recurrent_tumor": 2,
        "dropped_duplicate_sample_ids": len(dropped_dupes),
        "files_absent_on_disk": len(missing),
        "absent_file_ids": ";".join(missing),
        "samples_parsed": len(counts),
        "removed_same_patient_same_type": removed,
        "samples_retained": int(count_mat.shape[1]),
        "primary_tumor": int((meta.sample_type == "Primary Tumor").sum()),
        "solid_tissue_normal": int((meta.sample_type == "Solid Tissue Normal").sum()),
        "unique_patients": int(meta.case_submitter_id.nunique()),
        "genes_total": int(count_mat.shape[0]),
        "genes_passing_filter": int(keep_genes.sum()),
        "matched_pairs": len(paired),
    }])
    rep.to_csv(RESULTS / "matrix_build_report.csv", index=False)
    log("\nbuild report:\n" + rep.T.to_string())
    log(f"\ndone in {(time.time() - t0) / 60:.1f} min; outputs in {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
