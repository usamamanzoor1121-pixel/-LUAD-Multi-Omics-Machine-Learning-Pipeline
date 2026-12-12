"""Coding length and evidence of selection in the somatic mutation landscape.

The number of patients carrying a variant in a gene scales with the number of bases in
which a variant can occur, so raw mutation frequency is confounded by coding length.
Coding lengths are recovered from the CDS_position field of the variant records.

Normalising frequency per kilobase over-corrects, promoting short and sparsely mutated
genes. Selection is therefore assessed using synonymous variants within the same gene
as an internal neutral baseline: for each gene with at least ten coding variants, the
observed non-synonymous fraction is compared against the cohort-wide fraction by a
one-sided binomial test with Benjamini-Hochberg correction.

This is a simple dN/dS-style ratio test. It models no regional covariates such as
replication timing or chromatin state, and has little power for genes with few coding
variants; it is not a driver-discovery method.

Inputs   data/processed/LUAD_mutations_combined.csv.gz, data/raw/mutations/
Outputs  results/tables/mutation_gene_length_and_selection.csv,
         mutation_length_bias_summary.csv, gene_cds_lengths.csv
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

NONSYN = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
          "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Splice_Site",
          "Translation_Start_Site", "Nonstop_Mutation"}
SYN = {"Silent"}

# reference gene sets: large genes often read as length artifacts, and
# established lung adenocarcinoma cancer genes
CLAIMED_ARTIFACT = ["TTN", "MUC16", "CSMD3", "RYR2", "LRP1B", "ZFHX4", "USH2A",
                    "FLG", "XIRP2", "COL11A1"]
CLAIMED_DRIVER = ["TP53", "KRAS", "STK11", "KEAP1", "EGFR", "BRAF", "NF1",
                  "RB1", "SMARCA4", "PIK3CA", "MET", "ERBB2", "ATM", "CDKN2A"]


def log(msg: str = "") -> None:
    print(msg, flush=True)


def cds_length_from_position(series: pd.Series) -> pd.Series:
    """VEP writes CDS_position as 'pos/total'; take the denominator."""
    s = series.astype(str).str.split("/").str[-1]
    return pd.to_numeric(s, errors="coerce")


def build_gene_lengths(mut: pd.DataFrame) -> pd.Series:
    """Per-gene CDS length.

    The combined processed variant table keeps only a few columns, so if
    CDS_position is absent the raw per-aliquot MAF files are re-scanned for just
    the two columns needed. The result is cached so this is paid once.
    """
    cache = RESULTS / "gene_cds_lengths.csv"
    if cache.exists():
        s = pd.read_csv(cache).set_index("gene")["cds_length_bp"]
        log(f"  CDS length: loaded cached table for {int(s.notna().sum())} genes")
        return s.rename("cds_length_bp")

    if "CDS_position" in mut.columns:
        lens = cds_length_from_position(mut.CDS_position)
        s = (pd.DataFrame({"gene": mut.Hugo_Symbol, "len": lens})
             .dropna().groupby("gene")["len"].max())
    else:
        log("  CDS_position absent from the combined table -- re-scanning raw MAFs "
            "for Hugo_Symbol + CDS_position ...")
        mafs = sorted((ROOT / "data" / "raw" / "mutations").glob("*/*.maf.gz"))
        log(f"    {len(mafs)} MAF files to scan")
        best: dict[str, float] = {}
        for i, p in enumerate(mafs, 1):
            try:
                d = pd.read_csv(p, sep="\t", comment="#", low_memory=False,
                                usecols=["Hugo_Symbol", "CDS_position"])
            except Exception as exc:
                log(f"    warning: {p.name}: {type(exc).__name__}")
                continue
            d["len"] = cds_length_from_position(d.CDS_position)
            d = d.dropna(subset=["len"])
            for gene, v in d.groupby("Hugo_Symbol")["len"].max().items():
                if v > best.get(gene, 0):
                    best[gene] = float(v)
            if i % 150 == 0:
                log(f"    scanned {i}/{len(mafs)} ({len(best)} genes so far)")
        s = pd.Series(best, name="cds_length_bp").sort_index()

    s.index.name = "gene"
    s.rename("cds_length_bp").reset_index().to_csv(cache, index=False)
    log(f"  CDS length recovered for {len(s)} genes "
        f"(median {s.median():.0f} bp); cached to {cache.name}")
    return s.rename("cds_length_bp")


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log("=" * 78)
    log("Gene-length bias and synonymous-baseline selection test")
    log("=" * 78)

    log("loading combined cohort variant table ...")
    mut = pd.read_csv(PROC / "LUAD_mutations_combined.csv.gz", low_memory=False)
    log(f"  {len(mut)} variants, columns available: {len(mut.columns)}")

    needed = {"Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode"}
    missing = needed - set(mut.columns)
    if missing:
        log(f"  FATAL: required columns missing from the combined table: {missing}")
        return 1

    mut["patient"] = mut.Tumor_Sample_Barcode.str[:12]
    n_patients = mut.patient.nunique()
    log(f"  patients: {n_patients}")

    # ---- gene coding length
    gl = build_gene_lengths(mut)

    # ---- per-gene counts
    nonsyn = mut[mut.Variant_Classification.isin(NONSYN)]
    syn = mut[mut.Variant_Classification.isin(SYN)]
    log(f"  non-synonymous variants: {len(nonsyn)}, synonymous: {len(syn)}")

    pat_mut = (nonsyn.groupby("Hugo_Symbol").patient.nunique()
               .rename("n_patients_mutated"))
    n_ns = nonsyn.groupby("Hugo_Symbol").size().rename("n_nonsyn_variants")
    n_s = syn.groupby("Hugo_Symbol").size().rename("n_syn_variants")

    g = pd.concat([pat_mut, n_ns, n_s, gl], axis=1).fillna({"n_nonsyn_variants": 0,
                                                            "n_syn_variants": 0})
    g["n_patients_mutated"] = g.n_patients_mutated.fillna(0).astype(int)
    g["pct_patients"] = 100 * g.n_patients_mutated / n_patients
    g["nonsyn_per_kb_cds"] = g.n_nonsyn_variants / (g.cds_length_bp / 1000)
    g["patients_per_kb_cds"] = g.n_patients_mutated / (g.cds_length_bp / 1000)

    # ---- synonymous-baseline selection test
    tot_ns, tot_s = len(nonsyn), len(syn)
    p_exp = tot_ns / (tot_ns + tot_s)
    log(f"\ncohort-wide non-synonymous fraction (expected under neutrality): "
        f"{p_exp:.4f}")

    g["n_total_coding"] = g.n_nonsyn_variants + g.n_syn_variants
    testable = g.n_total_coding >= 10
    log(f"genes with >=10 coding variants (testable): {int(testable.sum())} "
        f"of {len(g)}")

    g["binom_p_excess_nonsyn"] = np.nan
    sub = g[testable]
    pv = [stats.binomtest(int(r.n_nonsyn_variants), int(r.n_total_coding),
                          p_exp, alternative="greater").pvalue
          for _, r in sub.iterrows()]
    g.loc[testable, "binom_p_excess_nonsyn"] = pv
    g.loc[testable, "binom_padj"] = multipletests(pv, method="fdr_bh")[1]
    g["nonsyn_fraction"] = g.n_nonsyn_variants / g.n_total_coding
    g["nonsyn_syn_ratio"] = g.n_nonsyn_variants / g.n_syn_variants.replace(0, np.nan)
    g["selection_signal"] = np.where(
        g.binom_padj < 0.05, "excess non-synonymous (FDR<0.05)",
        np.where(g.binom_padj.notna(), "consistent with neutral", "not testable"))

    g = g.sort_values("pct_patients", ascending=False)
    g.index.name = "gene"
    g.reset_index().to_csv(RESULTS / "mutation_gene_length_and_selection.csv", index=False)

    # ---- reporting
    log("\n" + "=" * 78)
    log("TOP 20 GENES BY RAW PATIENT FREQUENCY, with length and selection context")
    log("=" * 78)
    log(f"{'gene':10s} {'%pts':>6s} {'CDS bp':>8s} {'pts/kb':>7s} {'nsyn':>6s} "
        f"{'syn':>5s} {'N/S':>6s} {'sel padj':>10s}  verdict")
    log("-" * 96)
    for gene, r in g.head(20).iterrows():
        cds = f"{r.cds_length_bp:8.0f}" if pd.notna(r.cds_length_bp) else "     n/a"
        pk = f"{r.patients_per_kb_cds:7.2f}" if pd.notna(r.patients_per_kb_cds) else "    n/a"
        ns = f"{r.nonsyn_syn_ratio:6.2f}" if pd.notna(r.nonsyn_syn_ratio) else "   n/a"
        pj = f"{r.binom_padj:10.2e}" if pd.notna(r.binom_padj) else "       n/a"
        verdict = ("SELECTED" if r.binom_padj < 0.05 else "neutral") if pd.notna(r.binom_padj) else "untested"
        log(f"{gene:10s} {r.pct_patients:6.2f} {cds} {pk} "
            f"{int(r.n_nonsyn_variants):6d} {int(r.n_syn_variants):5d} {ns} {pj}  {verdict}")

    log("\n" + "=" * 78)
    log("TOP 20 BY LENGTH-NORMALISED FREQUENCY (patients mutated per kb of CDS)")
    log("=" * 78)
    norm = g[(g.cds_length_bp.notna()) & (g.n_patients_mutated >= 10)]
    norm = norm.sort_values("patients_per_kb_cds", ascending=False)
    log(f"{'gene':10s} {'pts/kb':>7s} {'%pts':>6s} {'CDS bp':>8s} {'sel padj':>10s}")
    log("-" * 50)
    for gene, r in norm.head(20).iterrows():
        pj = f"{r.binom_padj:10.2e}" if pd.notna(r.binom_padj) else "       n/a"
        log(f"{gene:10s} {r.patients_per_kb_cds:7.2f} {r.pct_patients:6.2f} "
            f"{r.cds_length_bp:8.0f} {pj}")

    log("\n" + "=" * 78)
    log("LENGTH ARTIFACT VERSUS SELECTION: REFERENCE GENE SETS")
    log("=" * 78)
    log("\nlarge, frequently mutated genes:")
    log(f"  {'gene':10s} {'%pts':>6s} {'rank':>5s} {'CDS bp':>8s} {'N/S':>6s} "
        f"{'sel padj':>10s}  verdict")
    g["freq_rank"] = g.pct_patients.rank(ascending=False, method="min")
    g["norm_rank"] = g.patients_per_kb_cds.rank(ascending=False, method="min")
    art_neutral = 0
    for gene in CLAIMED_ARTIFACT:
        if gene not in g.index:
            continue
        r = g.loc[gene]
        ns = f"{r.nonsyn_syn_ratio:6.2f}" if pd.notna(r.nonsyn_syn_ratio) else "   n/a"
        pj = f"{r.binom_padj:10.2e}" if pd.notna(r.binom_padj) else "       n/a"
        v = ("SELECTED" if r.binom_padj < 0.05 else "neutral") if pd.notna(r.binom_padj) else "untested"
        if v == "neutral":
            art_neutral += 1
        log(f"  {gene:10s} {r.pct_patients:6.2f} {int(r.freq_rank):5d} "
            f"{r.cds_length_bp if pd.notna(r.cds_length_bp) else 0:8.0f} {ns} {pj}  {v}")

    log("\nestablished lung adenocarcinoma cancer genes:")
    log(f"  {'gene':10s} {'%pts':>6s} {'rank':>5s} {'CDS bp':>8s} {'N/S':>6s} "
        f"{'sel padj':>10s}  verdict")
    drv_selected = 0
    for gene in CLAIMED_DRIVER:
        if gene not in g.index:
            continue
        r = g.loc[gene]
        ns = f"{r.nonsyn_syn_ratio:6.2f}" if pd.notna(r.nonsyn_syn_ratio) else "   n/a"
        pj = f"{r.binom_padj:10.2e}" if pd.notna(r.binom_padj) else "       n/a"
        v = ("SELECTED" if r.binom_padj < 0.05 else "neutral") if pd.notna(r.binom_padj) else "untested"
        if v == "SELECTED":
            drv_selected += 1
        log(f"  {gene:10s} {r.pct_patients:6.2f} {int(r.freq_rank):5d} "
            f"{r.cds_length_bp if pd.notna(r.cds_length_bp) else 0:8.0f} {ns} {pj}  {v}")

    log(f"\nSUMMARY: {art_neutral}/{len([x for x in CLAIMED_ARTIFACT if x in g.index])} "
        f"claimed length artifacts test as neutral; "
        f"{drv_selected}/{len([x for x in CLAIMED_DRIVER if x in g.index])} "
        f"claimed drivers test as positively selected.")
    log("Whether high mutation frequency reflects selection or target size is therefore")
    log("decided by the table above rather than by frequency alone.")

    summ = pd.DataFrame([{
        "patients": n_patients, "nonsyn_variants": tot_ns, "syn_variants": tot_s,
        "cohort_nonsyn_fraction": p_exp,
        "genes_total": len(g), "genes_testable": int(testable.sum()),
        "genes_selected_fdr05": int((g.binom_padj < 0.05).sum()),
        "claimed_artifacts_neutral": art_neutral,
        "claimed_artifacts_tested": len([x for x in CLAIMED_ARTIFACT if x in g.index]),
        "claimed_drivers_selected": drv_selected,
        "claimed_drivers_tested": len([x for x in CLAIMED_DRIVER if x in g.index]),
        "method": "one-sided binomial test of non-synonymous excess vs cohort-wide "
                  "non-synonymous fraction, synonymous variants in the same gene as "
                  "the internal neutral baseline; BH-corrected. NOT MutSigCV.",
    }])
    summ.to_csv(RESULTS / "mutation_length_bias_summary.csv", index=False)
    log(f"\ngenes with FDR<0.05 excess of non-synonymous mutations: "
        f"{int((g.binom_padj < 0.05).sum())}")
    top_sel = g[g.binom_padj < 0.05].sort_values("binom_padj").head(25)
    log("top 25 by selection evidence:")
    log("  " + ", ".join(top_sel.index.tolist()))

    log(f"\ndone in {(time.time() - t0) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    sys.exit(main())
