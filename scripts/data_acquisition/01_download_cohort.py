"""Download the open-access TCGA-LUAD cohort from the GDC API.

Retrieves every file listed in the GDC manifests for RNA sequencing, DNA methylation
and masked somatic mutation, and verifies each against the md5 checksum recorded in
its manifest. A file that fails verification is deleted and retried; one that fails
repeatedly is recorded in the status ledger rather than silently skipped.

The download is resumable: re-running fetches only what is missing or corrupt. Files
are written as data/raw/<modality>/<file_id>/<file_name> and are not kept in version
control.

Inputs   data/manifests/manifest_{rnaseq,methylation,mutations}.csv
Outputs  data/raw/<modality>/...                       (payloads)
         results/tables/download_cohort_status.csv      (per-file ledger)
"""

from __future__ import annotations

import hashlib
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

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

GDC_DATA = "https://api.gdc.cancer.gov/data/{}"
MODALITIES = {
    "rnaseq": "manifest_rnaseq.csv",
    "methylation": "manifest_methylation.csv",
    "mutations": "manifest_mutations.csv",
}
WORKERS = 8
MAX_ATTEMPTS = 4
CHUNK = 1 << 20  # 1 MiB


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)


def md5_of(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def target_path(modality: str, file_id: str, file_name: str) -> Path:
    return RAW / modality / file_id / file_name


def already_valid(path: Path, expected_md5: str) -> bool:
    """A file counts as present only if it exists, is non-empty and matches its md5."""
    if not path.is_file() or path.stat().st_size == 0:
        return False
    return md5_of(path) == expected_md5


def fetch_one(modality: str, row: pd.Series) -> dict:
    file_id = row["file_id"]
    file_name = row["file_name"]
    expected = str(row["md5sum"]).lower()
    dest = target_path(modality, file_id, file_name)

    if already_valid(dest, expected):
        return {"modality": modality, "file_id": file_id, "status": "already_present",
                "bytes": dest.stat().st_size, "attempts": 0}

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")

    last_err = ""
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            with requests.get(GDC_DATA.format(file_id), stream=True, timeout=(30, 300)) as resp:
                resp.raise_for_status()
                with open(tmp, "wb") as fh:
                    for chunk in resp.iter_content(chunk_size=CHUNK):
                        if chunk:
                            fh.write(chunk)
            got = md5_of(tmp)
            if got != expected:
                last_err = f"md5 mismatch (got {got}, want {expected})"
                tmp.unlink(missing_ok=True)
                time.sleep(2 * attempt)
                continue
            tmp.replace(dest)
            return {"modality": modality, "file_id": file_id, "status": "downloaded",
                    "bytes": dest.stat().st_size, "attempts": attempt}
        except Exception as exc:  # network/IO errors are expected and retried
            last_err = f"{type(exc).__name__}: {exc}"
            tmp.unlink(missing_ok=True)
            time.sleep(2 * attempt)

    return {"modality": modality, "file_id": file_id, "status": "FAILED",
            "bytes": 0, "attempts": MAX_ATTEMPTS, "error": last_err}


def run_modality(modality: str, manifest_name: str) -> pd.DataFrame:
    man = pd.read_csv(RAW / manifest_name).drop_duplicates("file_id").reset_index(drop=True)
    log(f"[{modality}] manifest lists {len(man)} unique files "
        f"({man.file_size.sum() / 1e9:.2f} GB declared)")

    records: list[dict] = []
    t0 = time.time()
    done = 0
    with ThreadPoolExecutor(WORKERS) as pool:
        futures = {pool.submit(fetch_one, modality, r): r["file_id"]
                   for _, r in man.iterrows()}
        for fut in as_completed(futures):
            rec = fut.result()
            records.append(rec)
            done += 1
            if done % 25 == 0 or done == len(man):
                got = sum(r["bytes"] for r in records if r["status"] == "downloaded")
                el = time.time() - t0
                rate = got / 1e6 / el if el > 0 else 0
                log(f"[{modality}] {done}/{len(man)} processed, "
                    f"{got / 1e6:.0f} MB new in {el / 60:.1f} min ({rate:.2f} MB/s)")

    df = pd.DataFrame(records)
    n_fail = (df.status == "FAILED").sum()
    log(f"[{modality}] COMPLETE: downloaded={int((df.status == 'downloaded').sum())}, "
        f"already_present={int((df.status == 'already_present').sum())}, failed={int(n_fail)}")
    if n_fail:
        for _, r in df[df.status == "FAILED"].iterrows():
            log(f"  [{modality}] FAILED {r.file_id}: {r.get('error', '')}")
    return df


def main() -> int:
    LOGS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    log("=" * 78)
    log("GDC payload download")
    log(f"RAW target: {RAW}")

    all_status = []
    for modality, manifest_name in MODALITIES.items():
        all_status.append(run_modality(modality, manifest_name))

    status = pd.concat(all_status, ignore_index=True)
    out = RESULTS / "download_status.csv"
    status.to_csv(out, index=False)
    log(f"status ledger written: {out}")

    summary = status.groupby(["modality", "status"]).size().unstack(fill_value=0)
    log("final summary:\n" + summary.to_string())

    total_failed = int((status.status == "FAILED").sum())
    log(f"TOTAL FAILED: {total_failed}")
    log("download complete")
    return 1 if total_failed else 0


if __name__ == "__main__":
    sys.exit(main())
