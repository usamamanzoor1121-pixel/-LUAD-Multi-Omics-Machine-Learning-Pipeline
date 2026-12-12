"""Characterisation of the non-coding fraction and the cellular origin of the
immunoglobulin signal.

Part A compares differentially expressed lncRNAs against a panel of transcripts
repeatedly reported in lung adenocarcinoma, assembled from the literature in advance.
Panel members that were testable but not significant, and those that did not pass the
expression filter, are reported alongside those recovered, so that absence of a result
is distinguishable from absence of expression.

Part B tests where the immunoglobulin signal comes from. A per-tumour immunoglobulin
score is correlated across tumours with B-lineage, plasma-cell and specificity marker
panels spanning T-cell, epithelial, endothelial, fibroblast and myeloid lineages. This
is a correlational test in bulk tissue: it can establish whether a signal co-varies
with one lineage more than another, and cannot establish cellular composition.

Inputs   results/tables/LUAD_DEG_results.csv, data/processed/LUAD_log2_normalized.csv
Outputs  results/tables/lncrna_known_luad_panel.csv, lncrna_significant_top.csv,
         immunoglobulin_marker_correlations.csv, immunoglobulin_marker_de_status.csv
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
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

# Inputs, both produced by scripts/transcriptomics/04_differential_expression.py.
DEG_PATH = TABLES / "LUAD_DEG_results.csv"
EXPR_PATH = PROC / "LUAD_log2_normalized.csv"
SUFFIX = ""

# ---------------------------------------------------------------------------
# Literature-curated lncRNA panel: lncRNAs repeatedly reported as dysregulated
# in lung adenocarcinoma / NSCLC. NON-EXHAUSTIVE and assembled for a recovery
# check, not as a systematic review. Aliases given where the GENCODE symbol
# differs from the name used in the literature.
# ---------------------------------------------------------------------------
KNOWN_LUAD_LNCRNA = {
    "MALAT1": "most-cited lung-cancer lncRNA (metastasis-associated)",
    "HOTAIR": "HOX antisense; reported pro-metastatic in NSCLC",
    "H19": "imprinted; reported oncogenic in lung cancer",
    "NEAT1": "paraspeckle lncRNA; reported upregulated in NSCLC",
    "PVT1": "MYC-adjacent; reported oncogenic in NSCLC",
    "UCA1": "reported oncogenic / EGFR-TKI resistance in NSCLC",
    "GAS5": "growth-arrest specific; reported tumour-suppressive",
    "TUG1": "taurine-upregulated 1; reported dysregulated in NSCLC",
    "XIST": "X-inactivation; reported dysregulated in NSCLC",
    "MEG3": "imprinted; reported tumour-suppressive",
    "CDKN2B-AS1": "ANRIL; CDKN2A/B locus antisense",
    "SOX2-OT": "SOX2 overlapping transcript; reported in lung cancer",
    "HOTTIP": "HOXA distal transcript; reported oncogenic",
    "CRNDE": "colorectal neoplasia differentially expressed; pan-cancer",
    "LUCAT1": "lung cancer associated transcript 1 (SCAL1); smoke-induced",
    "LINC00511": "reported oncogenic in NSCLC",
    "LINC00665": "reported oncogenic in LUAD",
    "SNHG1": "small nucleolar RNA host gene 1; pan-cancer oncogenic",
    "SNHG16": "small nucleolar RNA host gene 16",
    "DANCR": "differentiation antagonising lncRNA",
    "FENDRR": "FOXF1 adjacent; reported tumour-suppressive in lung",
    "MIR31HG": "miR-31 host gene; reported in lung cancer",
    "TP53TG1": "TP53 target 1",
    "LINC01234": "reported oncogenic in LUAD",
    "AFAP1-AS1": "AFAP1 antisense 1; reported oncogenic in NSCLC",
    "ZFAS1": "ZNFX1 antisense 1; pan-cancer",
    "NORAD": "LINC00657; non-coding RNA activated by DNA damage",
    "SFTA1P": "surfactant-associated 1 pseudogene; lung-specific, reported down in LUAD",
    "LINC00472": "reported tumour-suppressive / favourable prognosis in LUAD",
    "PCAT6": "prostate cancer associated transcript 6; reported in NSCLC",
    "MIR210HG": "miR-210 host gene; hypoxia-associated",
    "CASC9": "cancer susceptibility 9",
    "LINC00941": "reported oncogenic in LUAD",
    "ADAMTS9-AS2": "reported tumour-suppressive in lung cancer",
    "HAGLR": "HOXD-AS1; reported in LUAD",
}

B_LINEAGE = ["CD19", "MS4A1", "CD79A", "CD79B", "PAX5", "CR2", "TNFRSF13C", "BLNK"]
PLASMA_CELL = ["MZB1", "JCHAIN", "DERL3", "TNFRSF17", "PRDM1", "XBP1", "SDC1"]
SPECIFICITY = {
    "CD3E": "T cell", "CD8A": "T cell", "CD2": "T cell",
    "EPCAM": "epithelial", "KRT18": "epithelial", "NKX2-1": "lung epithelial",
    "PECAM1": "endothelial", "ACTA2": "stromal/smooth muscle", "COL1A1": "fibroblast",
    "PTPRC": "pan-leukocyte (CD45)", "CD68": "macrophage", "LYZ": "myeloid",
}


def log(msg: str = "") -> None:
    print(msg, flush=True)


# --------------------------------------------------------------- PART A
def part_a_lncrna(deg: pd.DataFrame) -> None:
    log("\n" + "=" * 78)
    log("PART A -- lncRNA characterisation")
    log("=" * 78)

    lnc_tested = deg[deg.gene_type == "lncRNA"]
    sig = deg[(deg.padj < 0.05) & (deg.log2FC.abs() > 1.5)]
    lnc_sig = sig[sig.gene_type == "lncRNA"]
    log(f"lncRNA features tested (passed count filter): {len(lnc_tested)}")
    log(f"lncRNA features significant (padj<0.05, |log2FC|>1.5): {len(lnc_sig)} "
        f"({(lnc_sig.log2FC > 0).sum()} up / {(lnc_sig.log2FC < 0).sum()} down)")

    # top significant lncRNAs by |log2FC| and by padj, for reporting
    top_fc = lnc_sig.reindex(lnc_sig.log2FC.abs().sort_values(ascending=False).index).head(25)
    top_p = lnc_sig.nsmallest(25, "padj")
    pd.concat([top_fc.assign(ranked_by="abs_log2FC"),
               top_p.assign(ranked_by="padj")]).to_csv(
        RESULTS / f"lncrna_significant_top{SUFFIX}.csv", index=False)
    log("\ntop 10 significant lncRNAs by |log2FC|:")
    for _, r in top_fc.head(10).iterrows():
        log(f"   {r.gene_name:18s} log2FC={r.log2FC:+8.2f}  padj={r.padj:.2e}  baseMean={r.baseMean:9.1f}")

    # recovery of the curated panel
    rows = []
    name_to_row = {}
    for _, r in deg.iterrows():
        name_to_row.setdefault(r.gene_name, r)

    for sym, why in KNOWN_LUAD_LNCRNA.items():
        hit = deg[deg.gene_name == sym]
        if hit.empty:
            rows.append({"lncRNA": sym, "rationale": why, "in_annotation": False,
                         "tested": False, "significant": False, "log2FC": np.nan,
                         "padj": np.nan, "baseMean": np.nan, "gene_type": np.nan,
                         "status": "NOT IN TESTED SET (filtered out or absent from annotation)"})
            continue
        h = hit.iloc[0]
        is_sig = bool((h.padj < 0.05) and (abs(h.log2FC) > 1.5))
        nominal = bool(pd.notna(h.padj) and h.padj < 0.05)
        if is_sig:
            status = f"SIGNIFICANT ({'UP' if h.log2FC > 0 else 'DOWN'})"
        elif nominal:
            status = "FDR-significant but |log2FC|<=1.5 (below effect-size threshold)"
        else:
            status = "tested, not significant"
        rows.append({"lncRNA": sym, "rationale": why, "in_annotation": True,
                     "tested": bool(pd.notna(h.padj)), "significant": is_sig,
                     "log2FC": float(h.log2FC), "padj": float(h.padj) if pd.notna(h.padj) else np.nan,
                     "baseMean": float(h.baseMean), "gene_type": h.gene_type, "status": status})

    panel = pd.DataFrame(rows).sort_values(["significant", "padj"], ascending=[False, True])
    panel.to_csv(RESULTS / f"lncrna_known_luad_panel{SUFFIX}.csv", index=False)

    n_tested = int(panel.tested.sum())
    n_sig = int(panel.significant.sum())
    log(f"\ncurated LUAD/NSCLC lncRNA panel: {len(panel)} members, "
        f"{n_tested} testable in this dataset, {n_sig} meeting full significance criteria")
    log("\npanel members meeting full significance criteria:")
    for _, r in panel[panel.significant].iterrows():
        log(f"   {r.lncRNA:14s} log2FC={r.log2FC:+7.2f} padj={r.padj:.2e}  ({r.rationale})")
    log("\npanel members tested but NOT significant (informative negatives):")
    for _, r in panel[(~panel.significant) & panel.tested].iterrows():
        fc = f"{r.log2FC:+6.2f}" if pd.notna(r.log2FC) else "   n/a"
        pv = f"{r.padj:.2e}" if pd.notna(r.padj) else "n/a"
        log(f"   {r.lncRNA:14s} log2FC={fc} padj={pv}   {r.status}")
    missing = panel[~panel.tested]
    if len(missing):
        log("\npanel members not testable here (count filter / annotation):")
        log("   " + ", ".join(missing.lncRNA.tolist()))


# --------------------------------------------------------------- PART B
def part_b_immunoglobulin(deg: pd.DataFrame) -> None:
    log("\n" + "=" * 78)
    log("PART B -- immunoglobulin specificity test")
    log("=" * 78)

    sig = deg[(deg.padj < 0.05) & (deg.log2FC.abs() > 1.5)]
    ig = sig[sig.gene_type.str.startswith("IG_", na=False)]
    log(f"significant immunoglobulin features: {len(ig)} "
        f"({(ig.log2FC > 0).sum()} up / {(ig.log2FC < 0).sum()} down)")

    log("loading normalised expression matrix (144 MB) ...")
    expr = pd.read_csv(EXPR_PATH, index_col=0)
    tumor_cols = [c for c in expr.columns if c.split("-")[3].startswith("01")]
    normal_cols = [c for c in expr.columns if c.split("-")[3].startswith("11")]
    log(f"matrix: {expr.shape[0]} genes x {expr.shape[1]} samples "
        f"({len(tumor_cols)} tumour, {len(normal_cols)} normal)")

    # Ig score per sample: mean across significant IG features
    ig_ids = [g for g in ig.gene_id if g in expr.index]
    ig_score = expr.loc[ig_ids, tumor_cols].mean(axis=0)
    log(f"Ig score computed from {len(ig_ids)} IG features across {len(tumor_cols)} tumours "
        f"(mean={ig_score.mean():.2f}, sd={ig_score.std():.2f})")

    # map symbol -> gene_id (prefer the most-expressed entry if duplicated)
    ann = deg[["gene_id", "gene_name", "baseMean"]].dropna(subset=["gene_name"])
    sym2id: dict[str, str] = {}
    for sym, grp in ann.groupby("gene_name"):
        gid = grp.sort_values("baseMean", ascending=False).gene_id.iloc[0]
        if gid in expr.index:
            sym2id[sym] = gid

    panels = [("B_LINEAGE", {s: "B cell" for s in B_LINEAGE}),
              ("PLASMA_CELL", {s: "plasma cell" for s in PLASMA_CELL}),
              ("SPECIFICITY", SPECIFICITY)]

    rows = []
    for panel_name, members in panels:
        for sym, note in members.items():
            gid = sym2id.get(sym)
            if gid is None:
                rows.append({"panel": panel_name, "marker": sym, "cell_type": note,
                             "n_tumors": len(tumor_cols), "spearman_rho": np.nan,
                             "p_value": np.nan, "available": False})
                continue
            vals = expr.loc[gid, tumor_cols]
            rho, p = stats.spearmanr(ig_score.values, vals.values)
            rows.append({"panel": panel_name, "marker": sym, "cell_type": note,
                         "n_tumors": len(tumor_cols), "spearman_rho": float(rho),
                         "p_value": float(p), "available": True})

    corr = pd.DataFrame(rows)
    ok = corr.available
    corr.loc[ok, "padj"] = multipletests(corr.loc[ok, "p_value"], method="fdr_bh")[1]
    corr = corr.sort_values(["panel", "spearman_rho"], ascending=[True, False])
    corr.to_csv(RESULTS / f"immunoglobulin_marker_correlations{SUFFIX}.csv", index=False)

    log("\nSpearman correlation of the Ig score with marker expression across tumours:")
    for panel_name, _ in panels:
        sub = corr[(corr.panel == panel_name) & corr.available]
        log(f"\n  [{panel_name}]  median |rho| = {sub.spearman_rho.abs().median():.3f}")
        for _, r in sub.iterrows():
            star = "***" if r.padj < 0.001 else ("**" if r.padj < 0.01 else ("*" if r.padj < 0.05 else "ns "))
            log(f"     {r.marker:9s} ({r.cell_type:22s}) rho={r.spearman_rho:+.3f} "
                f"padj={r.padj:.2e} {star}")
        miss = corr[(corr.panel == panel_name) & ~corr.available]
        if len(miss):
            log(f"     not available: {', '.join(miss.marker)}")

    # formal comparison between panels
    bl = corr[(corr.panel.isin(["B_LINEAGE", "PLASMA_CELL"])) & corr.available].spearman_rho.abs()
    nonimmune = corr[(corr.panel == "SPECIFICITY") & corr.available
                     & corr.cell_type.isin(["epithelial", "lung epithelial", "endothelial",
                                            "stromal/smooth muscle", "fibroblast"])].spearman_rho.abs()
    tcell = corr[(corr.panel == "SPECIFICITY") & corr.available
                 & (corr.cell_type == "T cell")].spearman_rho.abs()

    log("\n  --- specificity comparisons (|rho| distributions) ---")
    log(f"  B-lineage + plasma markers : median |rho| = {bl.median():.3f}  (n={len(bl)})")
    log(f"  T-cell markers             : median |rho| = {tcell.median():.3f}  (n={len(tcell)})")
    log(f"  epithelial/stromal/endoth. : median |rho| = {nonimmune.median():.3f}  (n={len(nonimmune)})")

    if len(bl) and len(nonimmune):
        u, p = stats.mannwhitneyu(bl, nonimmune, alternative="greater")
        log(f"  B-lineage vs non-immune    : Mann-Whitney U={u:.1f}, one-sided p={p:.4g}")
    if len(bl) and len(tcell):
        u2, p2 = stats.mannwhitneyu(bl, tcell, alternative="greater")
        log(f"  B-lineage vs T-cell        : Mann-Whitney U={u2:.1f}, one-sided p={p2:.4g}")
        log("   (a non-significant result here means the Ig signal tracks general immune")
        log("    infiltration rather than B-lineage specifically -- reported either way)")

    # DE status of the markers themselves
    mrows = []
    for panel_name, members in panels:
        for sym, note in members.items():
            h = deg[deg.gene_name == sym]
            if h.empty:
                mrows.append({"panel": panel_name, "marker": sym, "cell_type": note,
                              "tested": False, "log2FC": np.nan, "padj": np.nan,
                              "significant": False})
                continue
            hh = h.iloc[0]
            mrows.append({"panel": panel_name, "marker": sym, "cell_type": note,
                          "tested": bool(pd.notna(hh.padj)), "log2FC": float(hh.log2FC),
                          "padj": float(hh.padj) if pd.notna(hh.padj) else np.nan,
                          "significant": bool(pd.notna(hh.padj) and hh.padj < 0.05
                                              and abs(hh.log2FC) > 1.5)})
    mdf = pd.DataFrame(mrows)
    mdf.to_csv(RESULTS / f"immunoglobulin_marker_de_status{SUFFIX}.csv", index=False)

    log("\n  --- tumour-vs-normal DE status of the markers themselves ---")
    for panel_name, _ in panels:
        sub = mdf[(mdf.panel == panel_name) & mdf.tested]
        log(f"\n  [{panel_name}]")
        for _, r in sub.iterrows():
            tag = "SIG" if r.significant else "ns "
            log(f"     {r.marker:9s} log2FC={r.log2FC:+6.2f} padj={r.padj:.2e} {tag}")


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    log("=" * 78)
    log("Non-coding RNA characterisation and immunoglobulin specificity test")
    log("=" * 78)
    log(f"DE table : {DEG_PATH.name}")
    log(f"expression: {EXPR_PATH.name}")
    deg = pd.read_csv(DEG_PATH)
    part_a_lncrna(deg)
    part_b_immunoglobulin(deg)
    log(f"\nfiles written to {RESULTS}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
