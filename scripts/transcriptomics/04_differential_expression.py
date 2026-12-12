"""Differential expression between primary tumour and adjacent normal tissue.

Fits the DESeq2 model (median-of-ratios normalisation, negative-binomial GLM with
Cook's-distance outlier handling, Wald test) through pydeseq2, calling features
differentially expressed at Benjamini-Hochberg adjusted p < 0.05 and
|log2 fold change| > 1.5. Gene biotype is retained on every row so that the
composition of the result can be examined directly.

Because tumour and adjacent normal samples from the same patient are not independent,
the analysis is repeated as a paired Wilcoxon signed-rank test in the patients
contributing both, across the features called differentially expressed.

Inputs   data/processed/LUAD_raw_counts.csv, rnaseq_sample_metadata.csv,
         gene_annotation.csv, gene_count_filter.csv
Outputs  results/tables/LUAD_DEG_results.csv, LUAD_DEG_paired_sensitivity.csv,
         deg_biotype_breakdown.csv, data/processed/LUAD_log2_normalized.csv
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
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

PADJ, LFC = 0.05, 1.5


def log(msg: str = "") -> None:
    print(msg, flush=True)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log("=" * 78)
    log("Differential expression with pydeseq2")
    log("=" * 78)

    counts = pd.read_csv(PROCF / "LUAD_raw_counts.csv", index_col=0)
    meta = pd.read_csv(PROCF / "rnaseq_sample_metadata.csv")
    annot = pd.read_csv(PROCF / "gene_annotation.csv")
    keep = pd.read_csv(PROCF / "gene_count_filter.csv", index_col=0)

    counts = counts.loc[keep[keep.passed_count_filter].index]
    log(f"count matrix after filter: {counts.shape[0]} genes x {counts.shape[1]} samples")

    meta = meta.set_index("sample_submitter_id").loc[counts.columns]
    meta["condition"] = np.where(meta.sample_type == "Primary Tumor", "Tumor", "Normal")
    log(f"design: {meta.condition.value_counts().to_dict()}")

    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    log("\nfitting DESeq2 model via pydeseq2 (this is the slow step) ...")
    dds = DeseqDataSet(counts=counts.T, metadata=meta[["condition"]],
                       design="~condition", refit_cooks=True, n_cpus=4)
    dds.deseq2()
    log(f"  model fitted in {(time.time() - t0) / 60:.1f} min")

    stat = DeseqStats(dds, contrast=["condition", "Tumor", "Normal"], n_cpus=4)
    stat.summary()
    res = stat.results_df.copy()
    res.index.name = "gene_id"
    res = res.reset_index().rename(columns={"log2FoldChange": "log2FC"})
    res = res.merge(annot, on="gene_id", how="left")
    res["regulation"] = np.where(
        (res.padj < PADJ) & (res.log2FC > LFC), "UP",
        np.where((res.padj < PADJ) & (res.log2FC < -LFC), "DOWN", "NS"))

    sig = res[res.regulation != "NS"]
    pc = sig[sig.gene_type == "protein_coding"]
    log("\n--- differential expression results ---")
    log(f"genes tested                  : {int(res.padj.notna().sum())}")
    log(f"significant (all biotypes)    : {len(sig)} "
        f"({int((sig.regulation == 'UP').sum())} up / {int((sig.regulation == 'DOWN').sum())} down)")
    log(f"significant protein-coding    : {len(pc)} "
        f"({int((pc.regulation == 'UP').sum())} up / {int((pc.regulation == 'DOWN').sum())} down)")
    log(f"protein-coding share          : {100 * len(pc) / len(sig):.1f}%")

    bt = sig.gene_type.value_counts().rename_axis("gene_type").reset_index(name="n_significant")
    bt.to_csv(TABLES / "deg_biotype_breakdown.csv", index=False)
    log("\nbiotype composition of significant features:")
    for _, r in bt.head(12).iterrows():
        log(f"   {r.gene_type:38s} {r.n_significant:6d}")

    ig = sig[sig.gene_type.str.startswith("IG_", na=False)]
    log(f"\nimmunoglobulin segments significant: {len(ig)} "
        f"({int((ig.log2FC > 0).sum())} up / {int((ig.log2FC < 0).sum())} down); "
        f"median log2FC={ig.log2FC.median():.2f}")

    res.to_csv(TABLES / "LUAD_DEG_results.csv", index=False)

    # normalised expression for downstream use
    log("\nwriting normalised (log2) expression matrix ...")
    norm = pd.DataFrame(dds.layers["normed_counts"].T, index=counts.index,
                        columns=counts.columns)
    log2norm = np.log2(norm + 1)
    log2norm.to_csv(OUT / "LUAD_log2_normalized.csv")

    # ---- paired sensitivity on 58 pairs
    log("\n--- paired-sample sensitivity analysis ---")
    paired = set(pd.read_csv(PROCF / "paired_patients.csv").case_submitter_id)
    m = pd.read_csv(PROCF / "rnaseq_sample_metadata.csv")
    m = m[m.sample_submitter_id.isin(log2norm.columns) & m.case_submitter_id.isin(paired)]

    tum = (m[m.sample_type == "Primary Tumor"]
           .loc[:, ["case_submitter_id", "sample_submitter_id"]]
           .rename(columns={"sample_submitter_id": "tumor"}))
    nor = (m[m.sample_type == "Solid Tissue Normal"]
           .loc[:, ["case_submitter_id", "sample_submitter_id"]]
           .rename(columns={"sample_submitter_id": "normal"}))
    pair_map = tum.merge(nor, on="case_submitter_id", how="inner").dropna()
    log(f"matched pairs used: {len(pair_map)} (patients listed as paired: {len(paired)})")

    t_cols = pair_map["tumor"].tolist()
    n_cols = pair_map["normal"].tolist()
    sig_ids = sig.gene_id.tolist()
    T = log2norm.loc[sig_ids, t_cols].values
    N = log2norm.loc[sig_ids, n_cols].values
    diffs = T - N

    pvals, means = [], []
    for i in range(diffs.shape[0]):
        d = diffs[i]
        d = d[~np.isnan(d)]
        means.append(float(np.mean(d)) if len(d) else np.nan)
        if len(d) < 5 or np.allclose(d, 0):
            pvals.append(np.nan)
        else:
            pvals.append(float(wilcoxon(d, zero_method="wilcox").pvalue))
    ps = pd.DataFrame({"gene_id": sig_ids, "mean_log2FC_paired": means, "wilcoxon_p": pvals})
    ok = ps.wilcoxon_p.notna()
    ps.loc[ok, "wilcoxon_padj"] = multipletests(ps.loc[ok, "wilcoxon_p"], method="fdr_bh")[1]
    ps = ps.merge(sig[["gene_id", "gene_name", "gene_type", "log2FC", "padj", "regulation"]],
                  on="gene_id", how="left")
    ps.to_csv(TABLES / "LUAD_DEG_paired_sensitivity.csv", index=False)

    conc = (np.sign(ps.mean_log2FC_paired) == np.sign(ps.log2FC))
    still = (ps.wilcoxon_padj < 0.05)
    log(f"direction-concordant      : {100 * conc.mean():.1f}%")
    log(f"still significant (padj<.05): {100 * still.mean():.1f}%")

    log(f"\ndone in {(time.time() - t0) / 60:.1f} min; tables in {TABLES}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
