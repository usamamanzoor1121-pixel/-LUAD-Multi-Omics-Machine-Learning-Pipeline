"""Per-criterion accounting for the prespecified survival candidate rule.

A three-part convergence rule was specified in advance of the survival
analysis. A gene had to satisfy all three criteria simultaneously:

  C1  strict differential expression: adjusted p < 0.01 and |log2 FC| > 2
  C2  membership among the 15 highest-degree genes of the interaction network
  C3  membership in the 15-gene literature-curated candidate list

The rule returned no candidates. A zero-candidate outcome is uninformative
unless it is shown where the intersection closes, so each criterion is counted
separately here, then every pairwise intersection, then the triple
intersection. The per-gene differential-expression status of all 15 curated
genes is written out alongside, with the reason each one fails C1 where it
does, so the result can be read as a property of the rule rather than as a
claim about prognostic biology.

Two things the accounting is designed to settle:

  * whether C1 adds any constraint beyond C2. Network candidates are drawn from
    the fold-change-ranked list, so if every C2 gene already satisfies C1 the
    rule collapses to C2 AND C3.
  * whether the C1 thresholds are achievable by a curated cancer gene at all.
    If the largest absolute fold change in the whole curated list fell below
    the C1 threshold, the empty intersection would be structural -- fixed
    before any survival model is fitted -- rather than empirical.

Run after scripts/enrichment/09_enrichment_and_network.py (for the hub list)
and scripts/transcriptomics/04_differential_expression.py.

Inputs   results/tables/LUAD_DEG_results.csv
         results/tables/LUAD_hub_genes.csv
Outputs  results/tables/survival_convergence_rule_accounting.csv
         results/tables/survival_curated_gene_de_status.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ---- release layout ---------------------------------------
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
PROC = DATA / "processed"
RESULTS_DIR = ROOT / "results"
TABLES = RESULTS_DIR / "tables"

# Literature-curated lung adenocarcinoma cancer genes. Fixed in advance of the
# survival analysis; identical to the panel used in
# scripts/survival/15_survival_analysis.py.
CURATED = ["TP53", "KRAS", "EGFR", "STK11", "KEAP1", "MYC", "CDKN2A", "RB1",
           "NF1", "BRAF", "MET", "ERBB2", "PIK3CA", "ATM", "SMARCA4"]

C1_PADJ, C1_LFC = 0.01, 2.0
TOP_HUB_N = 15


def log(msg: str = "") -> None:
    print(msg, flush=True)


def main() -> int:
    TABLES.mkdir(parents=True, exist_ok=True)
    log("=" * 78)
    log("Per-criterion accounting for the survival candidate rule")
    log("=" * 78)

    deg = pd.read_csv(TABLES / "LUAD_DEG_results.csv")
    hubs = pd.read_csv(TABLES / "LUAD_hub_genes.csv").sort_values("rank")
    pc = deg[deg.gene_type == "protein_coding"]

    c1 = set(pc[(pc.padj < C1_PADJ) & (pc.log2FC.abs() > C1_LFC)].gene_name.dropna())
    c2 = set(hubs.gene.head(TOP_HUB_N))
    c3 = set(CURATED)

    i12, i13, i23 = c1 & c2, c1 & c3, c2 & c3
    i123 = c1 & c2 & c3

    log(f"\nC1  strict DE (padj < {C1_PADJ}, |log2FC| > {C1_LFC}), protein-coding : {len(c1)}")
    log(f"C2  top-{TOP_HUB_N} network genes by degree                            : {len(c2)}")
    log(f"C3  curated LUAD cancer genes                                 : {len(c3)}")
    log(f"\n    C1 and C2       = {len(i12):4d}   {sorted(i12) if i12 else ''}")
    log(f"    C1 and C3       = {len(i13):4d}   {sorted(i13) if i13 else ''}")
    log(f"    C2 and C3       = {len(i23):4d}   {sorted(i23) if i23 else ''}")
    log(f"    C1 and C2 and C3 = {len(i123):3d}   <- the candidate set the rule returns")

    c1_redundant = c2.issubset(c1)
    log(f"\nevery C2 gene also satisfies C1 : {c1_redundant}")
    if c1_redundant:
        log("  -> C1 adds no constraint beyond C2, because the network candidate pool is")
        log("     drawn from the fold-change-ranked list. The rule reduces to C2 and C3.")

    # ---- per-gene status of the curated list -----------------------------
    log("\n" + "-" * 78)
    log("Differential-expression status of the 15 curated genes")
    log("-" * 78)
    log(f"{'gene':10s} {'log2FC':>9s} {'|log2FC|':>9s} {'padj':>11s}  "
        f"{'meets C1':>8s}  {'reason if not':<30s}")
    rows = []
    for g in CURATED:
        h = pc[pc.gene_name == g]
        if h.empty:
            log(f"{g:10s} {'n/a':>9s} {'n/a':>9s} {'n/a':>11s}  {'no':>8s}  "
                f"{'not in tested set':<30s}")
            rows.append({"gene": g, "log2FC": np.nan, "padj": np.nan,
                         "meets_C1": False, "reason": "not tested"})
            continue
        r = h.iloc[0]
        meets = bool(r.padj < C1_PADJ and abs(r.log2FC) > C1_LFC)
        if meets:
            why = ""
        elif r.padj >= C1_PADJ:
            why = f"padj >= {C1_PADJ}"
        else:
            why = f"|log2FC| = {abs(r.log2FC):.2f} <= {C1_LFC}"
        log(f"{g:10s} {r.log2FC:+9.3f} {abs(r.log2FC):9.3f} {r.padj:11.2e}  "
            f"{'yes' if meets else 'no':>8s}  {why:<30s}")
        rows.append({"gene": g, "log2FC": float(r.log2FC), "padj": float(r.padj),
                     "meets_C1": meets, "reason": why})

    cur = pd.DataFrame(rows)
    max_abs = float(cur.log2FC.abs().max())
    n_meets = int(cur.meets_C1.sum())
    log(f"\nlargest |log2FC| in the curated list      : {max_abs:.3f}")
    log(f"C1 fold-change threshold                  : {C1_LFC}")
    log(f"curated genes satisfying C1 outright      : {n_meets}/{len(CURATED)}")

    if max_abs <= C1_LFC:
        log("\nThe C1 thresholds are unachievable for this curated list: the largest")
        log("absolute fold change in the list is below the rule's own threshold, so")
        log("C1 and C3 is empty before any survival model is fitted.")
    else:
        satisfied = sorted(cur.loc[cur.meets_C1, "gene"])
        log(f"\nThe C1 thresholds are achievable: {', '.join(satisfied)} satisfies C1.")
        log("The empty triple intersection is therefore driven by C2 and C3 -- no")
        log("curated cancer gene is among the highest-degree network genes -- and not")
        log("by thresholds that no curated gene could meet.")

    cur.to_csv(TABLES / "survival_curated_gene_de_status.csv", index=False)

    acc = pd.DataFrame([{
        "C1_strict_DE": len(c1), "C2_top_hubs": len(c2), "C3_curated": len(c3),
        "C1_and_C2": len(i12), "C1_and_C3": len(i13), "C2_and_C3": len(i23),
        "C1_C2_C3": len(i123),
        "C1_and_C3_genes": ";".join(sorted(i13)),
        "C2_and_C3_genes": ";".join(sorted(i23)),
        "C2_subset_of_C1": c1_redundant,
        "max_abs_log2FC_curated": max_abs,
        "C1_log2FC_threshold": C1_LFC,
        "C1_padj_threshold": C1_PADJ,
        "n_curated_meeting_C1": n_meets,
        "rule_structurally_empty": bool(max_abs <= C1_LFC),
    }])
    acc.to_csv(TABLES / "survival_convergence_rule_accounting.csv", index=False)

    log(f"\ndone; outputs in {TABLES}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
