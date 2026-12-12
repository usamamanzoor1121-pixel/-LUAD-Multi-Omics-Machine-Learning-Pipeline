"""Protein-interaction network, over-representation analysis and rank-based enrichment.

The 150 most increased and 150 most decreased protein-coding genes by fold change are
submitted to STRING (species 9606, required interaction score >= 700). Queries are
addressed to the version-stable endpoint and the database release recorded, so the
network is reproducible against a fixed version. Degree in the returned graph is a
property of the submitted gene set and of the database; it is not evidence of a
driver role.

Over-representation is tested by one-sided hypergeometric test against an explicit
background -- the protein-coding genes testable in this study -- using the locally
stored gene-set definitions. Rank-based enrichment is run in parallel on the complete
ranked gene list, because over-representation depends on a significance threshold and
on the background while the rank-based test depends on neither.

Inputs   results/tables/LUAD_DEG_results.csv, results/genesets/*.gmt
Outputs  results/tables/LUAD_ppi_edges.csv, LUAD_hub_genes.csv,
         LUAD_string_id_mapping.csv, ppi_candidate_pool.csv,
         string_version_used.txt, LUAD_pathway_enrichment.csv, gsea_<library>.csv
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import requests
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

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

STRING_API = "https://string-db.org/api"
TOP_N = 150
CONF = 700
SPECIES = 9606
LIBRARIES = ["KEGG_2021_Human", "GO_Biological_Process_2023"]
SEED = 42


def log(msg: str = "") -> None:
    print(msg, flush=True)


def load_gmt(lib: str) -> dict[str, list[str]]:
    terms = {}
    for line in (GSDIR / f"{lib}.gmt").read_text().strip().split("\n"):
        p = line.split("\t")
        if len(p) < 3:
            continue
        genes = [g.split(",")[0].strip() for g in p[2:] if g.strip()]
        if genes:
            terms[p[0]] = genes
    return terms


# ----------------------------------------------------------------- PPI
def run_ppi(deg: pd.DataFrame) -> tuple[pd.DataFrame, nx.Graph]:
    log("\n" + "=" * 78)
    log("1. Protein interaction network on the candidate pool")
    log("=" * 78)

    sig_pc = deg[(deg.regulation != "NS") & (deg.gene_type == "protein_coding")]
    up = sig_pc.nlargest(TOP_N, "log2FC")
    dn = sig_pc.nsmallest(TOP_N, "log2FC")
    pool = pd.concat([up, dn])[["gene_id", "gene_name", "gene_type", "log2FC",
                                "padj", "regulation"]]
    pool.to_csv(FULL / "ppi_candidate_pool.csv", index=False)
    genes = pool.gene_name.dropna().unique().tolist()
    log(f"candidate pool: {len(pool)} genes ({len(up)} up / {len(dn)} down), "
        f"{len(genes)} unique symbols, 100% protein-coding")

    # Resolve and pin the STRING release. The unversioned endpoint serves whatever
    # build is current, so the same query returns different networks over time.
    # Addressing the version-stable host fixes the network to a named release.
    ver = requests.get(f"{STRING_API}/json/version", timeout=120).json()[0]
    string_version = ver["string_version"]
    pinned = ver.get("stable_address", "https://string-db.org").rstrip("/") + "/api"
    log(f"STRING version reported: {string_version}")
    log(f"  pinning queries to version-stable host: {pinned}")
    (FULL / "string_version_used.txt").write_text(
        f"string_version\t{string_version}\nstable_address\t{pinned}\n"
        f"queried\t{time.strftime('%Y-%m-%d %H:%M:%S')}\n"
        f"required_score\t{CONF}\nspecies\t{SPECIES}\n")

    log(f"querying STRING (confidence >= {CONF}) ...")
    mp = requests.post(f"{pinned}/tsv/get_string_ids",
                       data={"identifiers": "\r".join(genes), "species": SPECIES,
                             "limit": 1, "caller_identity": "tcga_luad_extended"},
                       timeout=300)
    mp.raise_for_status()
    mapping = pd.read_csv(pd.io.common.StringIO(mp.text), sep="\t")
    # Current releases return queryIndex (0-based position in the submitted list)
    # but no queryItem; reconstruct the submitted symbol so the mapping table stays
    # interpretable on its own.
    if "queryItem" not in mapping.columns and "queryIndex" in mapping.columns:
        mapping["queryItem"] = mapping.queryIndex.map(
            {i: g for i, g in enumerate(genes)})
        log("  note: reconstructed `queryItem` from `queryIndex`")
    mapping.to_csv(FULL / "LUAD_string_id_mapping.csv", index=False)
    resolved = mapping.queryItem.nunique()
    log(f"  STRING resolved {resolved}/{len(genes)} symbols")
    unresolved = sorted(set(genes) - set(mapping.queryItem.dropna()))
    if unresolved:
        log(f"  unresolved symbols ({len(unresolved)}): {unresolved}")

    net = requests.post(f"{pinned}/tsv/network",
                        data={"identifiers": "\r".join(genes), "species": SPECIES,
                              "required_score": CONF, "caller_identity": "tcga_luad_extended"},
                        timeout=300)
    net.raise_for_status()
    edges = pd.read_csv(pd.io.common.StringIO(net.text), sep="\t")
    edges = edges.drop_duplicates(subset=["preferredName_A", "preferredName_B"])
    edges.to_csv(FULL / "LUAD_ppi_edges.csv", index=False)

    G = nx.Graph()
    G.add_edges_from(zip(edges.preferredName_A, edges.preferredName_B))
    G.remove_edges_from(nx.selfloop_edges(G))
    log(f"  network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

    degs = pd.Series(dict(G.degree())).sort_values(ascending=False)
    hubs = degs.reset_index()
    hubs.columns = ["gene", "degree"]
    hubs["rank"] = range(1, len(hubs) + 1)
    hubs = hubs.merge(pool[["gene_name", "gene_id", "log2FC", "padj", "regulation"]],
                      left_on="gene", right_on="gene_name", how="left")
    hubs.to_csv(FULL / "LUAD_hub_genes.csv", index=False)

    log("\n  top 20 hubs by degree centrality (computed on the full network):")
    for _, r in hubs.head(20).iterrows():
        lf = f"{r.log2FC:+6.2f}" if pd.notna(r.log2FC) else "   n/a"
        log(f"    {int(r['rank']):3d}. {r.gene:12s} degree={int(r.degree):3d} "
            f"log2FC={lf} ({r.regulation if pd.notna(r.regulation) else '?'})")
    return hubs, G


# ----------------------------------------------------------------- ORA
def run_ora(deg: pd.DataFrame) -> pd.DataFrame:
    log("\n" + "=" * 78)
    log("2. Over-representation analysis (explicit background, archived gene sets)")
    log("=" * 78)

    pc = deg[deg.gene_type == "protein_coding"]
    background = set(pc.gene_name.dropna())
    q = {"UP": set(pc.loc[pc.regulation == "UP", "gene_name"].dropna()),
         "DOWN": set(pc.loc[pc.regulation == "DOWN", "gene_name"].dropna())}
    log(f"background: {len(background)} protein-coding tested genes")
    log(f"query UP: {len(q['UP'])}, query DOWN: {len(q['DOWN'])}")

    rows = []
    for lib in LIBRARIES:
        terms = load_gmt(lib)
        for direction, query in q.items():
            qb = query & background
            recs = []
            for term, tgenes in terms.items():
                tb = set(tgenes) & background
                if not tb:
                    continue
                k = len(qb & tb)
                p = hypergeom.sf(k - 1, len(background), len(tb), len(qb))
                recs.append({"term": term, "overlap": k, "term_size_in_bg": len(tb),
                             "query_size_in_bg": len(qb), "pvalue": p,
                             "direction": direction, "library": lib,
                             "overlap_genes": ";".join(sorted(qb & tb))})
            sub = pd.DataFrame(recs)
            sub["padj"] = multipletests(sub.pvalue, method="fdr_bh")[1]
            rows.append(sub)
            log(f"  {lib:32s} {direction:5s}: {len(sub)} terms tested, "
                f"{int((sub.padj < 0.05).sum())} significant")
    ora = pd.concat(rows, ignore_index=True)
    ora.to_csv(FULL / "LUAD_pathway_enrichment.csv", index=False)
    log(f"\n  total significant terms: {int((ora.padj < 0.05).sum())}")
    return ora


# ----------------------------------------------------------------- GSEA
def run_gsea(deg: pd.DataFrame) -> pd.DataFrame:
    log("\n" + "=" * 78)
    log("3. GSEA on the ranked gene list")
    log("=" * 78)
    import gseapy

    pc = deg[(deg.gene_type == "protein_coding") & deg.stat.notna() & deg.gene_name.notna()]
    pc = pc.sort_values("baseMean", ascending=False).drop_duplicates("gene_name")
    rnk = pc.set_index("gene_name")["stat"].sort_values(ascending=False)
    log(f"ranked list: {len(rnk)} genes, {rnk.iloc[0]:+.1f} ({rnk.index[0]}) .. "
        f"{rnk.iloc[-1]:+.1f} ({rnk.index[-1]})")

    out = []
    for lib in LIBRARIES:
        terms = load_gmt(lib)
        pre = gseapy.prerank(rnk=rnk, gene_sets=terms, permutation_num=1000,
                             min_size=10, max_size=500, seed=SEED, threads=4,
                             outdir=None, verbose=False)
        res = pre.res2d.copy()
        res.columns = [c.strip() for c in res.columns]
        for c in ("NES", "ES", "NOM p-val", "FDR q-val"):
            res[c] = pd.to_numeric(res[c], errors="coerce")
        res["library"] = lib
        res["direction"] = np.where(res.NES > 0, "UP", "DOWN")
        res.to_csv(FULL / f"gsea_{lib}.csv", index=False)
        n = int((res["FDR q-val"] < 0.05).sum())
        log(f"  {lib:32s}: {len(res)} terms scored, {n} with FDR q<0.05")
        sig = res[res["FDR q-val"] < 0.05]
        sig = sig.reindex(sig.NES.abs().sort_values(ascending=False).index)
        for _, r in sig.head(10).iterrows():
            log(f"      {r['Term'][:60]:60s} NES={r.NES:+6.2f} q={r['FDR q-val']:.3g}")
        out.append(res)
    return pd.concat(out, ignore_index=True)



def main() -> int:
    FULL.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log("=" * 78)
    log("Protein interaction network, over-representation and GSEA")
    log("=" * 78)
    deg = pd.read_csv(FULL / "LUAD_DEG_results.csv")
    hubs, _ = run_ppi(deg)
    ora = run_ora(deg)
    run_gsea(deg)
    log(f"\ndone in {(time.time() - t0) / 60:.1f} min; outputs in {FULL}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
