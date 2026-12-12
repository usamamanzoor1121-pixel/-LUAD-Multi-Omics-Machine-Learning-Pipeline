"""Fetch and archive the gene-set definitions used for enrichment.

Enrichr serves whichever build of a library is current, so an enrichment
analysis that queries it live is not reproducible: the same gene list can
return different terms months later because the library changed underneath it.
This script downloads the GMT definitions once, stores them verbatim under
version control, and records a SHA-256 checksum, byte count, term count and
retrieval timestamp for each.

Everything downstream reads the archived GMT files, never the live endpoint, so
the enrichment results in results/tables/ can be regenerated exactly. If an
archived copy is already present it is reused and its modification time is
recorded as the retrieval time; delete the .gmt file to force a refresh, which
will change the checksum and therefore, legitimately, the results.

Run before scripts/enrichment/09_enrichment_and_network.py.

Outputs  results/genesets/KEGG_2021_Human.gmt
         results/genesets/GO_Biological_Process_2023.gmt
         results/genesets/genesets_provenance.csv
"""
from __future__ import annotations

import hashlib
import time
from pathlib import Path

import pandas as pd
import requests

# ---- release layout ---------------------------------------
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
MANIFESTS = DATA / "manifests"
RAW = DATA / "raw"
PROC = DATA / "processed"
ANNO = DATA / "annotation"
RESULTS_DIR = ROOT / "results"
TABLES = RESULTS_DIR / "tables"
GSDIR = RESULTS_DIR / "genesets"
LOGS = RESULTS_DIR / "logs"

LIBRARIES = ["KEGG_2021_Human", "GO_Biological_Process_2023"]
ENRICHR_GMT = "https://maayanlab.cloud/Enrichr/geneSetLibrary"


def log(msg: str = "") -> None:
    print(msg, flush=True)


def fetch_and_archive_genesets() -> dict[str, dict[str, list[str]]]:
    log("\n" + "=" * 78)
    log("Fetching and archiving gene-set definitions")
    log("=" * 78)
    GSDIR.mkdir(parents=True, exist_ok=True)
    libs: dict[str, dict[str, list[str]]] = {}
    prov = []

    for lib in LIBRARIES:
        dest = GSDIR / f"{lib}.gmt"
        if dest.exists():
            raw = dest.read_text()
            log(f"  {lib}: using already-archived copy ({len(raw) / 1e6:.1f} MB)")
            retrieved = time.strftime("%Y-%m-%d %H:%M:%S",
                                      time.localtime(dest.stat().st_mtime))
        else:
            r = requests.get(ENRICHR_GMT, params={"mode": "text", "libraryName": lib},
                             timeout=300)
            r.raise_for_status()
            raw = r.text
            dest.write_text(raw)
            retrieved = time.strftime("%Y-%m-%d %H:%M:%S")
            log(f"  {lib}: downloaded and archived ({len(raw) / 1e6:.1f} MB)")

        terms: dict[str, list[str]] = {}
        for line in raw.strip().split("\n"):
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            name = parts[0]
            genes = [g.split(",")[0].strip() for g in parts[2:] if g.strip()]
            if genes:
                terms[name] = genes
        libs[lib] = terms
        sizes = pd.Series({k: len(v) for k, v in terms.items()})
        log(f"      {len(terms)} terms, median size {sizes.median():.0f}, "
            f"{(sizes < 20).sum()} terms with <20 genes")
        prov.append({"library": lib, "file": dest.name, "n_terms": len(terms),
                     "sha256": hashlib.sha256(raw.encode()).hexdigest(),
                     "bytes": len(raw.encode()), "retrieved": retrieved,
                     "source": f"{ENRICHR_GMT}?mode=text&libraryName={lib}"})

    pd.DataFrame(prov).to_csv(GSDIR / "genesets_provenance.csv", index=False)
    log(f"  provenance written: {GSDIR / 'genesets_provenance.csv'}")
    return libs


if __name__ == "__main__":
    libs = fetch_and_archive_genesets()
    log("")
    for name, terms in libs.items():
        log(f"  {name}: {len(terms)} terms parsed")
    log("\ndone")
