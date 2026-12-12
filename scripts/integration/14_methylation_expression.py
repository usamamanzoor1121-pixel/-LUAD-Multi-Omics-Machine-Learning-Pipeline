"""Relationship between promoter DNA methylation and gene expression in matched tumours.

For patients contributing both assays, gene-level promoter methylation is correlated
with expression of the same gene across tumours, with Benjamini-Hochberg correction
across genes.

Three controls are applied. A positional control repeats the analysis on gene-body
probes of the same genes, because an artifact of the procedure, or a tissue-composition
effect acting uniformly across probes, would act in the same direction for both probe
classes. A permutation null shuffles sample labels between assays. Finally, the
gene-level methylation calls are tested for enrichment among genes expressed at lower
levels in tumour.

Bulk tissue composition co-varies with both modalities and is not measured here. These
are correlations, not demonstrations of regulation.

Inputs   results/tables/ tumour beta matrices, probe-gene map,
         data/processed/LUAD_log2_normalized.csv, results/tables/LUAD_DEG_results.csv
Outputs  results/tables/integration_gene_methylation_expression.csv,
         integration_summary.csv, integration_hypermethylated_vs_DE.csv
"""

from __future__ import annotations

import sys
import time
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

MIN_PROBES = 1
MIN_PATIENTS = 30
SEED = 42

# Genes whose promoter hypermethylation in lung cancer is repeatedly reported,
# used as a positive-control lookup (non-exhaustive, literature-curated).
KNOWN_METH_SILENCED = ["CDKN2A", "RASSF1", "RASSF1A", "MGMT", "DAPK1", "APC",
                       "CDH13", "RARB", "FHIT", "WIF1", "SFRP1", "SFRP2",
                       "PTEN", "BRCA1", "TIMP3", "CDH1", "SHOX2", "HOXA9",
                       "SOX17", "ZAP70", "TERT", "GATA4", "GATA5"]


def log(msg: str = "") -> None:
    print(msg, flush=True)


def gene_level_beta(beta: pd.DataFrame, pmap: pd.DataFrame,
                    region: str) -> pd.DataFrame:
    """Mean beta per gene per sample, for probes of one region class."""
    pm = pmap[(pmap.region == region) & pmap.genesUniq.notna()].copy()
    pm["gene"] = pm.genesUniq.str.split(";")
    pm = pm.explode("gene")
    pm["gene"] = pm.gene.str.strip()
    pm = pm[(pm.gene != "") & pm.probe_id.isin(beta.index)]
    log(f"  {region}: {pm.probe_id.nunique()} probes -> {pm.gene.nunique()} genes")
    j = beta.loc[pm.probe_id.values].copy()
    j["gene"] = pm.gene.values
    return j.groupby("gene").mean()


def correlate(gb: pd.DataFrame, expr_sym: pd.DataFrame,
              patients: list[str], label: str) -> pd.DataFrame:
    rows = []
    shared = [g for g in gb.index if g in expr_sym.index]
    for g in shared:
        b = gb.loc[g, patients].astype(float).values
        e = expr_sym.loc[g, patients].astype(float).values
        ok = np.isfinite(b) & np.isfinite(e)
        if ok.sum() < MIN_PATIENTS:
            continue
        if np.nanstd(b[ok]) == 0 or np.nanstd(e[ok]) == 0:
            continue
        rho, p = stats.spearmanr(b[ok], e[ok])
        if not np.isfinite(rho):
            continue
        rows.append({"gene": g, "region": label, "n_patients": int(ok.sum()),
                     "spearman_rho": float(rho), "pvalue": float(p),
                     "mean_beta": float(np.nanmean(b[ok])),
                     "mean_expr": float(np.nanmean(e[ok]))})
    df = pd.DataFrame(rows)
    if len(df):
        df["padj"] = multipletests(df.pvalue, method="fdr_bh")[1]
    return df


def main() -> int:
    t0 = time.time()
    log("=" * 78)
    log("Methylation-expression integration")
    log("=" * 78)

    prom_p = FULL / "LUAD_beta_matrix_tumor_promoter.parquet"
    if not prom_p.exists():
        log(f"FATAL: {prom_p} missing -- run scripts/methylation/13_methylation_analysis.py first")
        return 1

    prom = pd.read_parquet(prom_p)
    body = pd.read_parquet(FULL / "LUAD_beta_matrix_tumor_genebody_sample.parquet")
    pmap = pd.read_csv(FULL / "probe_gene_map_exported.csv")
    log(f"promoter beta : {prom.shape[0]} probes x {prom.shape[1]} tumours")
    log(f"gene-body beta: {body.shape[0]} probes x {body.shape[1]} tumours")

    expr = pd.read_csv(PROC / "LUAD_log2_normalized.csv", index_col=0)
    deg = pd.read_csv(FULL / "LUAD_DEG_results.csv")
    log(f"expression    : {expr.shape[0]} genes x {expr.shape[1]} samples")

    # ---- matched patients (by 12-char TCGA patient barcode)
    def pid(s: str) -> str:
        return "-".join(s.split("-")[:3])

    meth_pat = {pid(c): c for c in prom.columns}
    expr_pat = {pid(c): c for c in expr.columns if c.split("-")[3].startswith("01")}
    shared_pat = sorted(set(meth_pat) & set(expr_pat))
    log(f"\nmatched tumour patients (RNA-Seq AND methylation): {len(shared_pat)}")
    if len(shared_pat) < MIN_PATIENTS:
        log("FATAL: too few matched patients for integration")
        return 1

    prom = prom[[meth_pat[p] for p in shared_pat]]
    body = body[[meth_pat[p] for p in shared_pat]]
    prom.columns = body.columns = shared_pat
    expr_m = expr[[expr_pat[p] for p in shared_pat]]
    expr_m.columns = shared_pat

    # expression keyed by symbol (most-expressed entry per symbol)
    ann = deg[["gene_id", "gene_name", "baseMean"]].dropna(subset=["gene_name"])
    ann = ann.sort_values("baseMean", ascending=False).drop_duplicates("gene_name")
    ann = ann[ann.gene_id.isin(expr_m.index)]
    expr_sym = expr_m.loc[ann.gene_id.values].copy()
    expr_sym.index = ann.gene_name.values
    log(f"expression keyed by symbol: {expr_sym.shape[0]} genes")

    # ---- gene-level beta
    log("\n--- collapsing probes to genes ---")
    gprom = gene_level_beta(prom, pmap, "promoter")
    gbody = gene_level_beta(body, pmap, "gene_body")

    # ---- correlations
    log("\n--- Spearman correlation: gene-level beta vs expression across tumours ---")
    cp = correlate(gprom, expr_sym, shared_pat, "promoter")
    cb = correlate(gbody, expr_sym, shared_pat, "gene_body")
    log(f"  promoter : {len(cp)} genes tested")
    log(f"  gene body: {len(cb)} genes tested")

    for lbl, df in [("promoter", cp), ("gene_body", cb)]:
        if not len(df):
            continue
        neg = int((df.spearman_rho < 0).sum())
        sig_neg = int(((df.padj < 0.05) & (df.spearman_rho < 0)).sum())
        sig_pos = int(((df.padj < 0.05) & (df.spearman_rho > 0)).sum())
        log(f"\n  [{lbl}] median rho = {df.spearman_rho.median():+.4f}")
        log(f"    negative rho              : {neg}/{len(df)} ({100 * neg / len(df):.1f}%)")
        log(f"    FDR-significant negative  : {sig_neg} ({100 * sig_neg / len(df):.1f}%)")
        log(f"    FDR-significant positive  : {sig_pos} ({100 * sig_pos / len(df):.1f}%)")
        w = stats.wilcoxon(df.spearman_rho, alternative="less")
        log(f"    one-sided Wilcoxon that the rho distribution is shifted below 0: "
            f"p={w.pvalue:.3g}")

    # ---- control (a): promoter vs gene body on the SAME genes
    log("\n--- control (a): promoter vs gene-body, restricted to genes in both ---")
    both = cp.merge(cb, on="gene", suffixes=("_prom", "_body"))
    log(f"  genes with both promoter and gene-body probes: {len(both)}")
    if len(both) > 10:
        log(f"  median rho promoter : {both.spearman_rho_prom.median():+.4f}")
        log(f"  median rho gene body: {both.spearman_rho_body.median():+.4f}")
        w2 = stats.wilcoxon(both.spearman_rho_prom, both.spearman_rho_body,
                            alternative="less")
        log(f"  paired Wilcoxon (promoter more negative than body): p={w2.pvalue:.3g}")

    # ---- control (b): permutation null
    log("\n--- control (b): sample-label permutation null ---")
    rng = np.random.default_rng(SEED)
    perm = shared_pat.copy()
    rng.shuffle(perm)
    gprom_perm = gprom.copy()
    gprom_perm.columns = [dict(zip(shared_pat, perm))[c] for c in gprom.columns]
    gprom_perm = gprom_perm[shared_pat]
    cperm = correlate(gprom_perm, expr_sym, shared_pat, "promoter_permuted")
    log(f"  permuted median rho = {cperm.spearman_rho.median():+.4f} "
        f"(observed {cp.spearman_rho.median():+.4f})")
    log(f"  permuted FDR-significant negative: "
        f"{int(((cperm.padj < 0.05) & (cperm.spearman_rho < 0)).sum())} "
        f"(observed {int(((cp.padj < 0.05) & (cp.spearman_rho < 0)).sum())})")

    # ---- strongest inverse genes + positive controls
    log("\n--- strongest inverse promoter-methylation/expression relationships ---")
    top = cp[(cp.padj < 0.05) & (cp.spearman_rho < 0)].nsmallest(25, "spearman_rho")
    log(f"  {'gene':14s} {'rho':>8s} {'padj':>10s} {'mean_beta':>10s} {'mean_expr':>10s}")
    for _, r in top.iterrows():
        log(f"  {r.gene:14s} {r.spearman_rho:+8.3f} {r.padj:10.2e} "
            f"{r.mean_beta:10.3f} {r.mean_expr:10.2f}")

    log("\n--- literature-curated methylation-silenced genes in lung cancer ---")
    log(f"  {'gene':12s} {'rho':>8s} {'padj':>10s}  status")
    for g in KNOWN_METH_SILENCED:
        h = cp[cp.gene == g]
        if h.empty:
            log(f"  {g:12s} {'n/a':>8s} {'n/a':>10s}  not testable (no promoter probe / not expressed)")
            continue
        r = h.iloc[0]
        st = ("FDR-significant inverse" if r.padj < 0.05 and r.spearman_rho < 0
              else "FDR-significant positive" if r.padj < 0.05
              else "not significant")
        log(f"  {g:12s} {r.spearman_rho:+8.3f} {r.padj:10.2e}  {st}")

    # ---- control (c): promoter hypermethylation vs DE direction
    log("\n--- control (c): do promoter-hypermethylated genes show down-regulation? ---")
    gl_path = FULL / "methylation_gene_level.csv"
    link = pd.DataFrame()
    if gl_path.exists():
        gl = pd.read_csv(gl_path)
        d = deg[deg.gene_type == "protein_coding"][["gene_name", "log2FC", "padj", "regulation"]]
        d = d.rename(columns={"gene_name": "gene"}).drop_duplicates("gene")
        link = gl.merge(d, on="gene", how="inner")
        log(f"  genes with promoter methylation status AND a DE result: {len(link)}")
        tab = pd.crosstab(link.promoter_status, link.regulation)
        log("    " + tab.to_string().replace("\n", "\n    "))

        hyper = link[link.promoter_status == "promoter_hypermethylated"]
        other = link[link.promoter_status != "promoter_hypermethylated"]
        if len(hyper) > 5 and len(other) > 5:
            a = int((hyper.regulation == "DOWN").sum())
            b = int((hyper.regulation != "DOWN").sum())
            c = int((other.regulation == "DOWN").sum())
            dd = int((other.regulation != "DOWN").sum())
            orr, p = stats.fisher_exact([[a, b], [c, dd]], alternative="greater")
            log(f"\n  promoter-hypermethylated genes down-regulated: {a}/{a + b} "
                f"({100 * a / (a + b):.1f}%)")
            log(f"  all other genes down-regulated               : {c}/{c + dd} "
                f"({100 * c / (c + dd):.1f}%)")
            log(f"  Fisher exact (one-sided, enrichment for DOWN): OR={orr:.2f}, p={p:.3g}")
            log(f"\n  median log2FC, promoter-hypermethylated: {hyper.log2FC.median():+.3f}")
            log(f"  median log2FC, all others              : {other.log2FC.median():+.3f}")
            mw = stats.mannwhitneyu(hyper.log2FC, other.log2FC, alternative="less")
            log(f"  Mann-Whitney (hyper shifted lower): p={mw.pvalue:.3g}")
        link.to_csv(FULL / "integration_hypermethylated_vs_DE.csv", index=False)

    allc = pd.concat([cp, cb, cperm], ignore_index=True)
    allc.to_csv(FULL / "integration_gene_methylation_expression.csv", index=False)

    pd.DataFrame([{
        "matched_tumour_patients": len(shared_pat),
        "promoter_genes_tested": len(cp),
        "promoter_median_rho": cp.spearman_rho.median(),
        "promoter_pct_negative": 100 * (cp.spearman_rho < 0).mean(),
        "promoter_fdr_sig_negative": int(((cp.padj < 0.05) & (cp.spearman_rho < 0)).sum()),
        "promoter_fdr_sig_positive": int(((cp.padj < 0.05) & (cp.spearman_rho > 0)).sum()),
        "genebody_genes_tested": len(cb),
        "genebody_median_rho": cb.spearman_rho.median() if len(cb) else np.nan,
        "permuted_median_rho": cperm.spearman_rho.median() if len(cperm) else np.nan,
        "permuted_fdr_sig_negative": int(((cperm.padj < 0.05) & (cperm.spearman_rho < 0)).sum()) if len(cperm) else 0,
    }]).to_csv(FULL / "integration_summary.csv", index=False)

    log(f"\ndone in {(time.time() - t0) / 60:.1f} min; outputs in {FULL}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
