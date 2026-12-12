"""Association of candidate gene expression with overall survival.

A candidate set of established lung adenocarcinoma cancer genes is fixed in advance
from the literature, rather than derived from this cohort's own differential-expression
or network ranking, so that gene selection is independent of the outcome being tested.

Each gene is analysed in three prespecified ways: Kaplan-Meier estimation with log-rank
testing on a median expression split, Cox regression on continuous expression adjusted
for age, and Cox regression adjusted for age and pathologic stage. Benjamini-Hochberg
correction is applied across genes within each specification, and proportional-hazards
assumptions are tested for every fitted model.

For each null result the smallest hazard ratio detectable at 80% power is computed at
the realised event count and reported alongside it, so that a negative finding can be
interpreted quantitatively. Stage-adjusted models are fitted on patients with
documented stage; because stage documentation is itself associated with outcome, the
age-only model is also fitted on that same subset to separate the effect of adjustment
from the effect of restricting the sample.

Inputs   data/manifests/clinical_cases.csv, data/processed/rnaseq_sample_metadata.csv,
         results/tables/LUAD_DEG_results.csv, data/processed/LUAD_log2_normalized.csv
Outputs  results/tables/survival_curated_panel.csv, survival_cohort.csv,
         survival_power.csv, survival_ph_diagnostics.csv
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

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

CURATED = ["TP53", "KRAS", "EGFR", "STK11", "KEAP1", "MYC", "CDKN2A", "RB1",
           "NF1", "BRAF", "MET", "ERBB2", "PIK3CA", "ATM", "SMARCA4"]


def log(msg: str = "") -> None:
    print(msg, flush=True)


def stage_group(s) -> float:
    if pd.isna(s):
        return np.nan
    s = str(s)
    if s.startswith(("Stage IV", "Stage III")):
        return 1.0
    if s.startswith(("Stage II", "Stage I")):
        return 0.0
    return np.nan


def min_detectable_hr(n_events: int, alpha: float, power: float = 0.80) -> float:
    z_a = stats.norm.ppf(1 - alpha / 2)
    z_b = stats.norm.ppf(power)
    return float(np.exp((z_a + z_b) / np.sqrt(n_events * 0.25)))


def power_for_hr(n_events: int, hr: float, alpha: float) -> float:
    z_a = stats.norm.ppf(1 - alpha / 2)
    return float(stats.norm.cdf(abs(np.log(hr)) * np.sqrt(n_events * 0.25) - z_a))


def build_cohort() -> pd.DataFrame:
    clin = pd.read_csv(RAW / "clinical_cases.csv")
    meta = pd.read_csv(PROCF / "rnaseq_sample_metadata.csv")
    tum = (meta[meta.sample_type == "Primary Tumor"]
           .drop_duplicates("case_submitter_id")
           .merge(clin, left_on="case_submitter_id", right_on="submitter_id", how="left"))
    tum["event"] = (tum.vital_status == "Dead").astype(int)
    tum["time"] = np.where(tum.event == 1, tum.days_to_death, tum.days_to_last_follow_up)
    log(f"tumour patients with expression data : {len(tum)}")
    log(f"  missing follow-up time             : {int(tum.time.isna().sum())}")
    tum = tum.dropna(subset=["time"])
    tum = tum[tum.time > 0]
    tum["stage_adv"] = tum.ajcc_pathologic_stage.map(stage_group)
    log(f"survival-eligible cohort            : {len(tum)} patients, "
        f"{int(tum.event.sum())} events ({100 * tum.event.mean():.1f}%)")
    log(f"  stage documented                  : {int(tum.stage_adv.notna().sum())} "
        f"({100 * tum.stage_adv.notna().mean():.1f}%)")
    log(f"  median follow-up (days)           : {tum.time.median():.0f}")
    return tum


def main() -> int:
    FULL.mkdir(parents=True, exist_ok=True)
    log("=" * 78)
    log("Survival analysis")
    log("=" * 78)

    deg = pd.read_csv(FULL / "LUAD_DEG_results.csv")
    expr = pd.read_csv(PROC / "LUAD_log2_normalized.csv", index_col=0)
    surv = build_cohort()
    surv.to_csv(FULL / "survival_cohort.csv", index=False)

    n_events = int(surv.event.sum())
    log("\n--- power at the realised event count ---")
    pw_rows = []
    for alpha, lbl in [(0.05, "nominal"), (0.05 / 15, "Bonferroni/15")]:
        mdh = min_detectable_hr(n_events, alpha)
        log(f"  minimum detectable HR ({lbl:14s}) = {mdh:.2f} (or {1 / mdh:.2f})")
        pw_rows.append({"cohort": "full", "n": len(surv), "events": n_events,
                        "alpha_label": lbl, "alpha": alpha, "power": 0.80,
                        "quantity": "min detectable HR", "value": round(mdh, 3)})
    for hr in [1.14, 1.25, 1.5, 1.66, 2.0]:
        p = power_for_hr(n_events, hr, 0.05)
        log(f"  power to detect HR={hr:<5} = {100 * p:5.1f}%")
        pw_rows.append({"cohort": "full", "n": len(surv), "events": n_events,
                        "alpha_label": "nominal", "alpha": 0.05,
                        "power": round(p, 4), "quantity": f"power at HR={hr}",
                        "value": round(p, 4)})
    pd.DataFrame(pw_rows).to_csv(FULL / "survival_power.csv", index=False)

    # symbol -> gene_id
    pc = deg[deg.gene_type == "protein_coding"]
    sym2id = {}
    for g in CURATED:
        h = pc[pc.gene_name == g].sort_values("baseMean", ascending=False)
        if len(h) and h.gene_id.iloc[0] in expr.index:
            sym2id[g] = h.gene_id.iloc[0]
    log(f"\ncurated genes with expression available: {len(sym2id)}/{len(CURATED)}")

    rows, ph_rows = [], []
    for g in CURATED:
        gid = sym2id.get(g)
        if gid is None:
            rows.append({"gene": g, "status": "expression unavailable"})
            continue
        df = surv.copy()
        df["expr"] = df.sample_submitter_id.map(expr.loc[gid])
        df = df[df.expr.notna()]
        if len(df) < 20 or df.event.sum() < 10:
            rows.append({"gene": g, "status": "insufficient n/events"})
            continue

        med = df.expr.median()
        hi, lo = df[df.expr > med], df[df.expr <= med]
        lr = logrank_test(hi.time, lo.time, hi.event, lo.event)
        rec = {"gene": g, "status": "FIT", "n": len(df), "events": int(df.event.sum()),
               "logrank_p": float(lr.p_value), "n_high": len(hi), "n_low": len(lo),
               "events_high": int(hi.event.sum()), "events_low": int(lo.event.sum()),
               "de_log2FC": float(pc.loc[pc.gene_name == g, "log2FC"].iloc[0]),
               "de_padj": float(pc.loc[pc.gene_name == g, "padj"].iloc[0])}

        # (a) age-adjusted
        d1 = df[["time", "event", "expr", "age_at_index"]].dropna()
        c1 = CoxPHFitter().fit(d1, "time", "event")
        rec |= {"cox_age_n": len(d1), "cox_age_events": int(d1.event.sum()),
                "cox_age_HR": float(np.exp(c1.params_["expr"])),
                "cox_age_p": float(c1.summary.loc["expr", "p"]),
                "cox_age_CI_low": float(np.exp(c1.confidence_intervals_.loc["expr"].iloc[0])),
                "cox_age_CI_high": float(np.exp(c1.confidence_intervals_.loc["expr"].iloc[1]))}
        for cov in c1.params_.index:
            t = proportional_hazard_test(c1, d1, time_transform="rank").summary
            ph_rows.append({"gene": g, "model": "age", "covariate": cov,
                            "test_statistic": float(t.loc[cov, "test_statistic"]),
                            "p_value": float(t.loc[cov, "p"]),
                            "PH_violation_p_lt_0.05": bool(t.loc[cov, "p"] < 0.05)})

        # (b) age + stage adjusted
        d2 = df[["time", "event", "expr", "age_at_index", "stage_adv"]].dropna()
        if len(d2) >= 20 and d2.event.sum() >= 10:
            c2 = CoxPHFitter().fit(d2, "time", "event")
            rec |= {"cox_agestage_n": len(d2), "cox_agestage_events": int(d2.event.sum()),
                    "cox_agestage_HR": float(np.exp(c2.params_["expr"])),
                    "cox_agestage_p": float(c2.summary.loc["expr", "p"]),
                    "cox_agestage_CI_low": float(np.exp(c2.confidence_intervals_.loc["expr"].iloc[0])),
                    "cox_agestage_CI_high": float(np.exp(c2.confidence_intervals_.loc["expr"].iloc[1])),
                    "stage_HR": float(np.exp(c2.params_["stage_adv"])),
                    "stage_p": float(c2.summary.loc["stage_adv", "p"])}
            t2 = proportional_hazard_test(c2, d2, time_transform="rank").summary
            for cov in c2.params_.index:
                ph_rows.append({"gene": g, "model": "age+stage", "covariate": cov,
                                "test_statistic": float(t2.loc[cov, "test_statistic"]),
                                "p_value": float(t2.loc[cov, "p"]),
                                "PH_violation_p_lt_0.05": bool(t2.loc[cov, "p"] < 0.05)})

            # (c) age-only on the SAME complete-case subset, to separate the effect of
            #     adjustment from the effect of restricting the sample
            c3 = CoxPHFitter().fit(d2[["time", "event", "expr", "age_at_index"]], "time", "event")
            rec |= {"cox_age_on_stage_subset_HR": float(np.exp(c3.params_["expr"])),
                    "cox_age_on_stage_subset_p": float(c3.summary.loc["expr", "p"])}
        rows.append(rec)

    out = pd.DataFrame(rows)
    fit = out.status == "FIT"
    for src, dst in [("logrank_p", "logrank_padj"), ("cox_age_p", "cox_age_padj"),
                     ("cox_agestage_p", "cox_agestage_padj")]:
        ok = fit & out[src].notna()
        out.loc[ok, dst] = multipletests(out.loc[ok, src], method="fdr_bh")[1]

    log(f"\n{'gene':9s} {'n':>4s} {'ev':>4s} {'logrank p':>10s} {'padj':>7s} | "
        f"{'HR(age)':>8s} {'p':>8s} {'padj':>7s} | {'HR(a+st)':>9s} {'p':>8s} {'padj':>7s}")
    log("-" * 100)
    for _, r in out[fit].sort_values("logrank_p").iterrows():
        hr2 = f"{r.cox_agestage_HR:.3f}" if pd.notna(r.get("cox_agestage_HR")) else "n/a"
        p2 = f"{r.cox_agestage_p:.4f}" if pd.notna(r.get("cox_agestage_p")) else "n/a"
        j2 = f"{r.cox_agestage_padj:.3f}" if pd.notna(r.get("cox_agestage_padj")) else "n/a"
        log(f"{r.gene:9s} {int(r.n):4d} {int(r.events):4d} {r.logrank_p:10.4f} "
            f"{r.logrank_padj:7.3f} | {r.cox_age_HR:8.3f} {r.cox_age_p:8.4f} "
            f"{r.cox_age_padj:7.3f} | {hr2:>9s} {p2:>8s} {j2:>7s}")

    n_lr = int((out.loc[fit, "logrank_padj"] < 0.05).sum())
    n_ca = int((out.loc[fit, "cox_age_padj"] < 0.05).sum())
    n_cs = int((out.loc[fit, "cox_agestage_padj"] < 0.05).sum())
    log(f"\nFDR-significant: log-rank {n_lr}/{int(fit.sum())}, "
        f"Cox(age) {n_ca}/{int(fit.sum())}, Cox(age+stage) {n_cs}/{int(fit.sum())}")

    log("\n--- TP53: what the complete-case restriction does ---")
    t = out[out.gene == "TP53"]
    if len(t) and pd.notna(t.iloc[0].get("cox_agestage_HR")):
        r = t.iloc[0]
        log(f"  age-only, ALL patients            : HR={r.cox_age_HR:.3f} p={r.cox_age_p:.4f} "
            f"(n={int(r.cox_age_n)}, events={int(r.cox_age_events)})")
        log(f"  age-only, stage-documented subset : HR={r.cox_age_on_stage_subset_HR:.3f} "
            f"p={r.cox_age_on_stage_subset_p:.4f}")
        log(f"  age+stage, stage-documented subset: HR={r.cox_agestage_HR:.3f} "
            f"p={r.cox_agestage_p:.4f} (n={int(r.cox_agestage_n)}, events={int(r.cox_agestage_events)})")
        log("  -> if the two age-only estimates agree, the complete-case restriction is")
        log("     benign; if they diverge, stage documentation is itself informative")
        log("     about outcome and stage-adjusted estimates must be read with care.")

    ph = pd.DataFrame(ph_rows).drop_duplicates(["gene", "model", "covariate"])
    ph.to_csv(FULL / "survival_ph_diagnostics.csv", index=False)
    nv = int(ph["PH_violation_p_lt_0.05"].sum())
    log(f"\nPH diagnostics: {len(ph)} covariate-level tests, {nv} violations at p<0.05")
    if nv:
        for _, r in ph[ph["PH_violation_p_lt_0.05"]].iterrows():
            log(f"   VIOLATION {r.gene} [{r.model}] {r.covariate}: p={r.p_value:.4f}")

    if "stage_HR" in out:
        sh = out.loc[fit, "stage_HR"].dropna()
        sp = out.loc[fit, "stage_p"].dropna()
        log(f"\nstage covariate (III/IV vs I/II): median HR={sh.median():.2f}, "
            f"median p={sp.median():.3g}")
        log("  (positive control: a strongly prognostic stage term alongside null gene")
        log("   terms shows the models can detect real prognostic signal at this n)")

    out.to_csv(FULL / "survival_curated_panel.csv", index=False)
    log(f"\ndone; outputs in {FULL}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
