"""Enrichment diagnostics: method agreement and gene-family dependence.

Two checks on the enrichment result.

First, agreement between over-representation and rank-based enrichment is tabulated per
library and direction. The two methods make different assumptions, so terms recovered
by only one should be treated as provisional.

Second, a gene-family dependence test. Replication-dependent histone genes are
annotated members of several mutually unrelated gene sets, so coordinated histone
induction in proliferating tissue can produce enrichment of apparently unrelated
pathways. Removing the family from the query and repeating the identical test
distinguishes annotations that depend on it from those that do not.

Inputs   results/tables/LUAD_DEG_results.csv, LUAD_pathway_enrichment.csv,
         gsea_<library>.csv, results/genesets/*.gmt
Outputs  results/tables/gsea_vs_ora_comparison.csv,
         enrichment_histone_depletion.csv, histone_genes_identified.csv
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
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

LIBRARIES = ["KEGG_2021_Human", "GO_Biological_Process_2023"]

HISTONE_RE = re.compile(
    r"^(H1-\d+|H2AC\d+[A-Z]*|H2AB\d+|H2AJ|H2AW|H2AX|H2AZ\d*|"
    r"H2BC\d+[A-Z]*|H2BU\d+|H2BW\d+|H3C\d+|H3-\d+[A-Z]*|H3Y\d+|"
    r"H4C\d+|H4-\d+)$")

FLAGGED = ["Systemic lupus erythematosus", "Alcoholism",
           "Neutrophil extracellular trap formation",
           "Maturity onset diabetes of the young",
           "Neuroactive ligand-receptor interaction",
           "Cell cycle", "DNA replication"]


def log(m: str = "") -> None:
    print(m, flush=True)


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


def ora(query: set[str], background: set[str], terms: dict) -> pd.DataFrame:
    qb = query & background
    rows = []
    for term, tg in terms.items():
        tb = set(tg) & background
        if not tb:
            continue
        k = len(qb & tb)
        rows.append({"term": term, "overlap": k, "term_size_in_bg": len(tb),
                     "query_size_in_bg": len(qb),
                     "pvalue": hypergeom.sf(k - 1, len(background), len(tb), len(qb))})
    df = pd.DataFrame(rows)
    df["padj"] = multipletests(df.pvalue, method="fdr_bh")[1]
    return df.set_index("term")


def main() -> int:
    log("=" * 74)
    log("Enrichment diagnostics: ORA versus GSEA, and gene-family dependence")
    log("=" * 74)

    deg = pd.read_csv(FULL / "LUAD_DEG_results.csv")
    pc = deg[deg.gene_type == "protein_coding"]
    background = set(pc.gene_name.dropna())
    q_up = set(pc.loc[pc.regulation == "UP", "gene_name"].dropna())
    q_dn = set(pc.loc[pc.regulation == "DOWN", "gene_name"].dropna())
    log(f"background {len(background)}, UP {len(q_up)}, DOWN {len(q_dn)}")

    ora_tab = pd.read_csv(FULL / "LUAD_pathway_enrichment.csv")

    # ---------------- 1. ORA vs GSEA concordance
    log("\n--- 1. ORA vs GSEA concordance ---")
    rows = []
    for lib in LIBRARIES:
        g = pd.read_csv(FULL / f"gsea_{lib}.csv")
        g["direction"] = np.where(g.NES > 0, "UP", "DOWN")
        for d in ("UP", "DOWN"):
            o = ora_tab[(ora_tab.library == lib) & (ora_tab.direction == d) & (ora_tab.padj < 0.05)]
            gg = g[(g.direction == d) & (g["FDR q-val"] < 0.05)]
            oset, gset = set(o.term), set(gg["Term"])
            both = oset & gset
            rows.append({"library": lib, "direction": d,
                         "ora_significant": len(oset), "gsea_significant": len(gset),
                         "in_both": len(both), "ora_only": len(oset - gset),
                         "gsea_only": len(gset - oset),
                         "jaccard": round(len(both) / len(oset | gset), 3) if (oset | gset) else np.nan,
                         "shared_terms": "; ".join(sorted(both))})
            log(f"  {lib:28s} {d:5s} ORA={len(oset):4d} GSEA={len(gset):4d} both={len(both):4d}")
    cmp = pd.DataFrame(rows)
    cmp.to_csv(FULL / "gsea_vs_ora_comparison.csv", index=False)
    up = cmp[cmp.direction == "UP"]
    dn = cmp[cmp.direction == "DOWN"]
    log(f"\n  UP   : {int(up.in_both.sum())} of {int(up.ora_significant.sum())} ORA terms corroborated by GSEA")
    log(f"  DOWN : {int(dn.in_both.sum())} of {int(dn.ora_significant.sum())} ORA terms corroborated by GSEA")

    # ---------------- 2. histone depletion
    log("\n--- 2. histone-depletion diagnostic ---")
    hist_all = {g for g in background if HISTONE_RE.match(str(g))}
    hist_up = q_up & hist_all
    log(f"  histone genes in background {len(hist_all)}, in UP query {len(hist_up)} "
        f"({100 * len(hist_up) / len(q_up):.1f}% of {len(q_up)})")
    log("  " + ", ".join(sorted(hist_up)))

    hdf = pd.DataFrame({"gene": sorted(hist_all)})
    hdf["in_UP_query"] = hdf.gene.isin(hist_up)
    hdf = hdf.merge(pc[["gene_name", "log2FC", "padj"]].rename(columns={"gene_name": "gene"}),
                    on="gene", how="left")
    hdf.to_csv(FULL / "histone_genes_identified.csv", index=False)
    if len(hist_up):
        log(f"  median log2FC of histone genes in UP set: "
            f"{hdf.loc[hdf.in_UP_query, 'log2FC'].median():+.2f}")

    q_dep = q_up - hist_all
    out = []
    for lib in LIBRARIES:
        terms = load_gmt(lib)
        full_r = ora(q_up, background, terms)
        dep_r = ora(q_dep, background, terms)
        both = full_r.join(dep_r, lsuffix="_full", rsuffix="_depleted")
        both["library"] = lib
        both["n_histone_in_term"] = [len(set(terms[t]) & hist_all) for t in both.index]
        both["sig_full"] = both.padj_full < 0.05
        both["sig_depleted"] = both.padj_depleted < 0.05
        both["lost_significance"] = both.sig_full & ~both.sig_depleted
        out.append(both.reset_index())
        n_lost = int(both.lost_significance.sum())
        log(f"\n  {lib} (UP): {int(both.sig_full.sum())} significant -> "
            f"{int(both.sig_depleted.sum())} after depletion; {n_lost} lost")
        if n_lost:
            for t, r in both[both.lost_significance].sort_values("padj_full").head(12).iterrows():
                log(f"    LOST {str(t)[:52]:52s} {r.padj_full:.2e} -> {r.padj_depleted:.2e} "
                    f"(histones in term: {int(r.n_histone_in_term)})")
        log("  flagged terms:")
        for t in FLAGGED:
            if t in both.index:
                r = both.loc[t]
                v = ("HISTONE-DRIVEN" if r.sig_full and not r.sig_depleted else
                     "survives" if r.sig_full else "not significant")
                log(f"    {t[:48]:48s} {r.padj_full:.2e} -> {r.padj_depleted:.2e}  {v}")

    allout = pd.concat(out, ignore_index=True)
    allout.to_csv(FULL / "enrichment_histone_depletion.csv", index=False)
    log(f"\ndone; outputs in {FULL}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
