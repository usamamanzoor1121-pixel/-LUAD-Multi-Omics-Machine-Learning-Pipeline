"""Differential DNA methylation and probe-to-gene annotation.

Beta values are assembled into a probe x sample matrix, probes with more than 10%
missing values excluded, and the remainder logit-transformed to M-values and compared
between primary tumour and adjacent normal by Welch's t-test with Benjamini-Hochberg
correction. Effect size is reported as the difference in mean beta.

Two properties of the data are checked rather than assumed. The normality underlying
the parametric test is tested per group, and the entire differential analysis is
repeated with a rank-based test so the calls can be assessed for dependence on that
assumption. Probes are then mapped to genes using the annotation matched to the
pipeline that generated these beta values, including distance to the nearest
transcription start site, so that promoter-proximal and gene-body probes can be
distinguished -- the direction of methylation change differs between them.

Testing is performed in probe blocks so that neither the full M-value matrix nor the
testing routine's intermediates exist at full size.

Inputs   data/manifests/manifest_methylation.csv, data/raw/methylation/,
         data/annotation/HM450.hg38.manifest.gencode.v41.tsv.gz
Outputs  results/tables/LUAD_methylation_dmp.csv.gz, LUAD_methylation_summary.csv,
         methylation_gene_level.csv, methylation_assumption_checks.csv,
         methylation_sample_metadata.csv, tumour beta matrices for integration
"""

from __future__ import annotations

import gc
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

PADJ, DBETA = 0.05, 0.20
MAX_MISSING_FRAC = 0.10
PROMOTER_WINDOW = 1500
N_NORMALITY_PROBES = 2000
SEED = 42
CHUNK = 40000          # probes per testing chunk; bounds peak memory


def log(msg: str = "") -> None:
    print(msg, flush=True)


def mvals(block: np.ndarray) -> np.ndarray:
    """Beta -> M-value for one probe block, staying in float32."""
    bc = np.clip(block, 0.001, 0.999)
    return np.log2(bc / (1 - bc))


def build_beta_matrix() -> tuple[np.ndarray, list[str], pd.DataFrame]:
    man = pd.read_csv(RAW / "manifest_methylation.csv").drop_duplicates("file_id")
    man = man[man.sample_type != "Recurrent Tumor"]
    log(f"manifest (excl. Recurrent Tumor): {len(man)} files")
    log(f"  {man.sample_type.value_counts().to_dict()}")

    # one sample per patient per type, deterministic
    before = len(man)
    man = (man.sort_values(["sample_submitter_id", "file_name"])
           .drop_duplicates("sample_submitter_id")
           .sort_values(["case_submitter_id", "sample_type", "sample_submitter_id"])
           .drop_duplicates(["case_submitter_id", "sample_type"], keep="first"))
    log(f"  after sample/patient dedup: {len(man)} (removed {before - len(man)})")

    probe_index = None
    cols, meta_rows, missing = [], [], []
    mats = []
    for i, (_, r) in enumerate(man.iterrows(), 1):
        d = RAW / "methylation" / r.file_id
        files = sorted(d.glob("*.txt")) if d.exists() else []
        if not files:
            missing.append(r.file_id)
            continue
        df = pd.read_csv(files[0], sep="\t", header=None,
                         names=["probe", "beta"], dtype={"probe": str})
        if probe_index is None:
            probe_index = df.probe.values
            pos = {p: k for k, p in enumerate(probe_index)}
        vals = np.full(len(probe_index), np.nan, dtype=np.float32)
        idx = df.probe.map(pos)
        ok = idx.notna()
        vals[idx[ok].astype(int).values] = df.beta.values[ok.values].astype(np.float32)
        mats.append(vals)
        cols.append(r.sample_submitter_id)
        meta_rows.append({"sample_submitter_id": r.sample_submitter_id,
                          "case_submitter_id": r.case_submitter_id,
                          "sample_type": r.sample_type, "file_id": r.file_id})
        if i % 50 == 0:
            log(f"  parsed {i}/{len(man)} ...")

    beta = np.column_stack(mats)
    meta = pd.DataFrame(meta_rows)
    log(f"\nbeta matrix: {beta.shape[0]} probes x {beta.shape[1]} samples "
        f"({beta.nbytes / 1e9:.2f} GB float32)")
    log(f"  {meta.sample_type.value_counts().to_dict()}")
    if missing:
        log(f"  files absent on disk: {len(missing)}")
    return beta, list(probe_index), meta


def main() -> int:
    FULL.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log("=" * 78)
    log("DNA methylation analysis")
    log("=" * 78)

    beta, probes, meta = build_beta_matrix()
    meta.to_csv(FULL / "methylation_sample_metadata.csv", index=False)
    probes = np.array(probes)

    is_t = (meta.sample_type == "Primary Tumor").values
    is_n = (meta.sample_type == "Solid Tissue Normal").values
    nt, nn = int(is_t.sum()), int(is_n.sum())
    log(f"\ngroups: {nt} Primary Tumor vs {nn} Solid Tissue Normal")

    # ---- missingness rules
    n_missing = np.isnan(beta).sum(axis=1)
    complete = n_missing == 0
    lenient = n_missing <= MAX_MISSING_FRAC * beta.shape[1]
    log(f"\nprobe retention:")
    log(f"  complete-case (0 missing): {int(complete.sum())}")
    log(f"  <= {MAX_MISSING_FRAC:.0%} missing (rule used here)  : {int(lenient.sum())}")
    log(f"  -> complete-case retention falls as cohort size grows, so both rules")
    log(f"     are reported")

    keep = lenient
    B = beta[keep]
    P = probes[keep]
    del beta                      # the full matrix is no longer needed
    gc.collect()
    log(f"analysing {B.shape[0]} probes")

    mean_t = np.nanmean(B[:, is_t], axis=1)
    mean_n = np.nanmean(B[:, is_n], axis=1)
    dbeta = mean_t - mean_n
    gc.collect()

    # ---- assumption checks (on a probe sample only, so memory stays bounded)
    log("\n--- distributional assumption checks ---")
    rng = np.random.default_rng(SEED)
    samp = np.sort(rng.choice(B.shape[0], size=min(N_NORMALITY_PROBES, B.shape[0]),
                              replace=False))
    Msamp = mvals(B[samp])
    checks = []
    for label, cols in [("tumor", is_t), ("normal", is_n)]:
        arr = Msamp[:, cols]
        ps = []
        for i in range(arr.shape[0]):
            v = arr[i][~np.isnan(arr[i])]
            if len(v) >= 20:
                ps.append(stats.normaltest(v).pvalue)
        ps = np.array(ps)
        frac = float((ps < 0.05).mean())
        log(f"  {label:7s}: D'Agostino K^2 on {len(ps)} random probes -- "
            f"{100 * frac:.1f}% reject normality at p<0.05")
        checks.append({"check": f"normality_{label}", "n_probes_tested": len(ps),
                       "fraction_rejecting_p05": frac})
    del Msamp
    gc.collect()
    log("  (M-value transformation improves but does not guarantee normality; the")
    log("   rank-based test below is therefore run as the robustness check)")

    # ---- differential testing, chunked over probes to bound peak memory
    #      Both tests run on M-values of the same chunk, so neither the full
    #      M matrix nor scipy's masked intermediates ever exist at full size.
    log(f"\n--- differential testing in chunks of {CHUNK:,} probes ---")
    n = B.shape[0]
    tp = np.full(n, np.nan)
    up = np.full(n, np.nan)
    for start in range(0, n, CHUNK):
        stop = min(start + CHUNK, n)
        Mc = mvals(B[start:stop])
        mt, mn = Mc[:, is_t], Mc[:, is_n]
        with np.errstate(invalid="ignore"):
            tp[start:stop] = np.asarray(
                stats.ttest_ind(mt, mn, axis=1, equal_var=False,
                                nan_policy="omit")[1], dtype=float)
            up[start:stop] = np.asarray(
                stats.mannwhitneyu(mt, mn, axis=1, alternative="two-sided",
                                   nan_policy="omit")[1], dtype=float)
        del Mc, mt, mn
        gc.collect()
        log(f"  {stop:,}/{n:,} probes tested")

    log("\n--- Welch t-test on M-values (primary test) ---")
    tp_ok = np.isfinite(tp)
    tpadj = np.full_like(tp, np.nan)
    tpadj[tp_ok] = multipletests(tp[tp_ok], method="fdr_bh")[1]

    hyper = (tpadj < PADJ) & (dbeta >= DBETA)
    hypo = (tpadj < PADJ) & (dbeta <= -DBETA)
    log(f"  hypermethylated (padj<{PADJ}, dbeta>=+{DBETA}): {int(np.nansum(hyper))}")
    log(f"  hypomethylated  (padj<{PADJ}, dbeta<=-{DBETA}): {int(np.nansum(hypo))}")
    log(f"  stable                                        : "
        f"{int(B.shape[0] - np.nansum(hyper) - np.nansum(hypo))}")

    log("\n--- Mann-Whitney U robustness check (rank-based, no normality assumption) ---")
    up_ok = np.isfinite(up)
    upadj = np.full_like(up, np.nan)
    upadj[up_ok] = multipletests(up[up_ok], method="fdr_bh")[1]
    mw_hyper = (upadj < PADJ) & (dbeta >= DBETA)
    mw_hypo = (upadj < PADJ) & (dbeta <= -DBETA)
    log(f"  hypermethylated: {int(np.nansum(mw_hyper))}")
    log(f"  hypomethylated : {int(np.nansum(mw_hypo))}")
    agree = int(np.nansum((hyper | hypo) & (mw_hyper | mw_hypo)))
    union = int(np.nansum((hyper | hypo) | (mw_hyper | mw_hypo)))
    log(f"  DMP concordance t-test vs Mann-Whitney: {agree}/{union} "
        f"(Jaccard={agree / union:.3f})")
    checks.append({"check": "dmp_concordance_ttest_vs_mannwhitney",
                   "n_probes_tested": union, "fraction_rejecting_p05": agree / union})
    pd.DataFrame(checks).to_csv(FULL / "methylation_assumption_checks.csv", index=False)

    status = np.where(hyper, "Hypermethylated", np.where(hypo, "Hypomethylated", "Stable"))
    dmp = pd.DataFrame({
        "probe_id": P, "delta_beta": dbeta,
        "mean_beta_tumor": mean_t, "mean_beta_normal": mean_n,
        "pvalue": tp, "padj": tpadj,
        "mw_pvalue": up, "mw_padj": upadj,
        "n_missing": n_missing[keep], "status": status})

    # ---- probe-to-gene annotation
    log("\n--- probe-to-gene annotation (SeSAMe / Zhou-lab HM450 GENCODE v41) ---")
    anno_path = ANNO / "HM450.hg38.manifest.gencode.v41.tsv.gz"
    if anno_path.exists():
        an = pd.read_csv(anno_path, sep="\t", compression="gzip",
                         usecols=["probeID", "genesUniq", "geneNames",
                                  "transcriptTypes", "distToTSS"])
        log(f"  annotation rows: {len(an)}")
        an = an.rename(columns={"probeID": "probe_id"})

        def nearest_tss(x):
            if pd.isna(x):
                return np.nan
            try:
                vals = [abs(float(v)) for v in str(x).split(";") if v not in ("", "NA")]
                return min(vals) if vals else np.nan
            except ValueError:
                return np.nan

        an["abs_dist_to_tss"] = an.distToTSS.map(nearest_tss)
        an["region"] = np.where(an.abs_dist_to_tss <= PROMOTER_WINDOW, "promoter",
                                np.where(an.abs_dist_to_tss.notna(), "gene_body", "intergenic"))
        dmp = dmp.merge(an[["probe_id", "genesUniq", "abs_dist_to_tss", "region"]],
                        on="probe_id", how="left")
        log(f"  probes annotated to >=1 gene: {int(dmp.genesUniq.notna().sum())} "
            f"of {len(dmp)}")
        log(f"  region split: {dmp.region.value_counts().to_dict()}")

        log("\n  DMP status by region:")
        ct = pd.crosstab(dmp.region, dmp.status)
        log("    " + ct.to_string().replace("\n", "\n    "))
        hyp_frac = (ct.get("Hypermethylated", 0) / ct.sum(axis=1)).round(4)
        log(f"\n  fraction hypermethylated by region: {hyp_frac.to_dict()}")
        log("  (CpG-island promoter hypermethylation with global hypomethylation")
        log("   elsewhere is the canonical cancer methylome pattern; this is the")
        log("   first time this analysis can test for it at all)")

        # gene-level summary, promoter probes only
        log("\n  building gene-level promoter summary ...")
        prom = dmp[(dmp.region == "promoter") & dmp.genesUniq.notna()].copy()
        prom["gene"] = prom.genesUniq.str.split(";")
        prom = prom.explode("gene")
        prom["gene"] = prom.gene.str.strip()
        prom = prom[prom.gene != ""]
        gl = prom.groupby("gene").agg(
            n_promoter_probes=("probe_id", "count"),
            mean_delta_beta=("delta_beta", "mean"),
            min_padj=("padj", "min"),
            n_hyper=("status", lambda s: int((s == "Hypermethylated").sum())),
            n_hypo=("status", lambda s: int((s == "Hypomethylated").sum())),
        ).reset_index()
        gl["promoter_status"] = np.where(
            gl.n_hyper > gl.n_hypo, "promoter_hypermethylated",
            np.where(gl.n_hypo > gl.n_hyper, "promoter_hypomethylated", "no_net_change"))
        gl.to_csv(FULL / "methylation_gene_level.csv", index=False)
        log(f"  genes with >=1 annotated promoter probe: {len(gl)}")
        log(f"  {gl.promoter_status.value_counts().to_dict()}")
        top = gl[gl.n_hyper > 0].nlargest(15, "mean_delta_beta")
        log("\n  top 15 genes by mean promoter delta-beta (hypermethylated):")
        for _, r in top.iterrows():
            log(f"    {r.gene:14s} dbeta={r.mean_delta_beta:+.3f} "
                f"probes={int(r.n_promoter_probes)} hyper={int(r.n_hyper)} "
                f"padj={r.min_padj:.2e}")
    else:
        log(f"  WARNING: annotation file not found at {anno_path}; "
            f"reporting probe level only")

    dmp.to_csv(FULL / "LUAD_methylation_dmp.csv.gz", index=False,
               compression="gzip")
    pd.DataFrame({"status": ["Stable", "Hypermethylated", "Hypomethylated"],
                  "count": [int((status == "Stable").sum()),
                            int((status == "Hypermethylated").sum()),
                            int((status == "Hypomethylated").sum())]}
                 ).to_csv(FULL / "LUAD_methylation_summary.csv", index=False)

    # ---- tumour beta matrices for integration
    # Promoter probes in full (these carry the hypothesis); plus a seeded random
    # sample of gene-body probes, which the integration step uses as a specificity control. The
    # gene-body set is subsampled only to bound file size, and the seed is fixed.
    log("\n--- exporting tumour beta matrices for the integration step ---")
    if "region" in dmp.columns:
        tumor_ids = meta.loc[is_t, "sample_submitter_id"].values

        sel = (dmp.region == "promoter").values
        tb = pd.DataFrame(B[sel][:, is_t], index=P[sel], columns=tumor_ids)
        tb.index.name = "probe_id"
        tb.to_parquet(FULL / "LUAD_beta_matrix_tumor_promoter.parquet")
        log(f"  promoter : {tb.shape[0]} probes x {tb.shape[1]} tumours")

        body_idx = np.where((dmp.region == "gene_body").values)[0]
        n_body = min(60000, len(body_idx))
        pick = np.random.default_rng(SEED).choice(body_idx, size=n_body, replace=False)
        pick.sort()
        gb = pd.DataFrame(B[pick][:, is_t], index=P[pick], columns=tumor_ids)
        gb.index.name = "probe_id"
        gb.to_parquet(FULL / "LUAD_beta_matrix_tumor_genebody_sample.parquet")
        log(f"  gene body: {gb.shape[0]} probes (seeded random sample of "
            f"{len(body_idx)}) x {gb.shape[1]} tumours")

        # probe -> gene map for the exported probes, so the integration step need not re-read the annotation
        pm = dmp.loc[sel | np.isin(np.arange(len(dmp)), pick),
                     ["probe_id", "genesUniq", "abs_dist_to_tss", "region"]]
        pm.to_csv(FULL / "probe_gene_map_exported.csv", index=False)
        log(f"  probe->gene map for exported probes: {len(pm)} rows")

    log(f"\ndone in {(time.time() - t0) / 60:.1f} min; outputs in {FULL}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
