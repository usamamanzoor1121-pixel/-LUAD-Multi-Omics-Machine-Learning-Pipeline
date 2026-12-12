"""Check that the deposited result tables still reproduce the reported values.

Every quantity the paper states is recomputed here from the tables under
results/, and compared against the value the paper reports. The reference
values in CHECKS are frozen copies of the published numbers: they are what a
reader should obtain, so if re-running the pipeline moves any of them this
script fails and names the quantity, its source table, and both values.

This is a consistency check on the deposited tables. It is not a unit-test
suite: this repository contains no per-function tests, and this script does not
exercise the analysis code in isolation. It answers one question only -- do the
committed tables still carry the numbers the paper reports?

Integer quantities must match exactly. Rounded quantities must match at the
precision at which the paper states them.

Run it against the committed tables at any time, or after re-running the
pipeline to confirm the re-run reproduces the published analysis.

Usage   python3 scripts/validation/19_validate_results.py
Exit    0 if every check passes, 1 otherwise.
"""

from __future__ import annotations

import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

# ---- release layout ---------------------------------------
ROOT = Path(__file__).resolve().parents[2]

_cache: dict[str, pd.DataFrame] = {}


def tbl(rel: str) -> pd.DataFrame:
    """Load a deposited table by its repository-relative path, once."""
    if rel not in _cache:
        p = ROOT / rel
        if not p.exists():
            raise FileNotFoundError(f"{rel} is not present; run the pipeline step "
                                    f"that produces it (see docs/workflow.md)")
        _cache[rel] = pd.read_csv(p)
    return _cache[rel]


DEG = "results/tables/LUAD_DEG_results.csv"


def sig() -> pd.DataFrame:
    """Differentially expressed features (adjusted p < 0.05, |log2 FC| > 1)."""
    d = tbl(DEG)
    return d[d.regulation != "NS"]


def gene(symbol: str) -> pd.Series:
    return tbl(DEG).query("gene_name == @symbol").iloc[0]


def cvdir(direction: str) -> pd.DataFrame:
    d = tbl("results/tables/gsea_vs_ora_comparison.csv")
    return d[d.direction == direction]


def vclass(cls: str) -> float:
    d = tbl("results/tables/LUAD_variant_classification.csv")
    return float(d[d.Variant_Classification == cls]["count"].iloc[0])


def glen(symbol: str, field: str) -> float:
    d = tbl("results/tables/mutation_gene_length_and_selection.csv").set_index("gene")
    return float(d.loc[symbol, field])


def metsum(status: str) -> int:
    d = tbl("results/tables/LUAD_methylation_summary.csv").set_index("status")
    return int(d["count"].get(status, 0))


def dmpratio(region: str) -> float:
    d = tbl("results/tables/LUAD_methylation_dmp.csv.gz")
    ct = pd.crosstab(d.region, d.status)
    return float(ct.loc[region, "Hypermethylated"] / ct.loc[region, "Hypomethylated"])


def isum(field: str):
    return tbl("results/tables/integration_summary.csv").iloc[0][field]


def svfit() -> pd.DataFrame:
    d = tbl("results/tables/survival_curated_panel.csv")
    return d[d.status == "FIT"]


def svgene(symbol: str) -> pd.Series:
    d = svfit()
    return d[d.gene == symbol].iloc[0]


def mindetectable() -> float:
    d = tbl("results/tables/survival_power.csv")
    m = d[(d.quantity == "min detectable HR") & (d.alpha_label == "nominal")]
    return float(m.value.iloc[0])


def rule(field: str):
    return tbl("results/tables/survival_convergence_rule_accounting.csv").iloc[0][field]


# (id, quantity, source table, how it is recomputed, value reported in the paper)
CHECKS = [
    ('COH-1', 'RNA-seq primary tumours',
     'data/processed/rnaseq_sample_metadata.csv',
     lambda: int((tbl("data/processed/rnaseq_sample_metadata.csv").sample_type == "Primary Tumor").sum()),
     517),
    ('COH-2', 'RNA-seq adjacent normals',
     'data/processed/rnaseq_sample_metadata.csv',
     lambda: int((tbl("data/processed/rnaseq_sample_metadata.csv").sample_type == "Solid Tissue Normal").sum()),
     59),
    ('COH-3', 'RNA-seq patients',
     'data/processed/rnaseq_sample_metadata.csv',
     lambda: int(tbl("data/processed/rnaseq_sample_metadata.csv").case_submitter_id.nunique()),
     518),
    ('COH-4', 'matched tumour-normal pairs',
     'data/processed/paired_patients.csv',
     lambda: int(len(tbl("data/processed/paired_patients.csv"))),
     58),
    ('COH-5', 'methylation tumours',
     'results/tables/methylation_sample_metadata.csv',
     lambda: int((tbl("results/tables/methylation_sample_metadata.csv").sample_type == "Primary Tumor").sum()),
     458),
    ('COH-6', 'methylation adjacent normals',
     'results/tables/methylation_sample_metadata.csv',
     lambda: int((tbl("results/tables/methylation_sample_metadata.csv").sample_type == "Solid Tissue Normal").sum()),
     32),
    ('DE-1', 'genes tested',
     'results/tables/LUAD_DEG_results.csv',
     lambda: int(tbl("results/tables/LUAD_DEG_results.csv").padj.notna().sum()),
     26216),
    ('DE-2', 'differentially expressed features',
     'results/tables/LUAD_DEG_results.csv',
     lambda: int(len(sig())),
     5075),
    ('DE-3', 'higher in tumour',
     'results/tables/LUAD_DEG_results.csv',
     lambda: int((sig().regulation == "UP").sum()),
     3671),
    ('DE-4', 'lower in tumour',
     'results/tables/LUAD_DEG_results.csv',
     lambda: int((sig().regulation == "DOWN").sum()),
     1404),
    ('DE-5', 'protein-coding features',
     'results/tables/LUAD_DEG_results.csv',
     lambda: int((sig().gene_type == "protein_coding").sum()),
     2918),
    ('DE-6', 'protein-coding share (%)',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(100 * float((sig().gene_type == "protein_coding").sum()) / len(sig()), 1),
     57.5),
    ('DE-7', 'lncRNA features',
     'results/tables/LUAD_DEG_results.csv',
     lambda: int((sig().gene_type == "lncRNA").sum()),
     1466),
    ('DE-8', 'immunoglobulin segments',
     'results/tables/LUAD_DEG_results.csv',
     lambda: int(sig().gene_type.str.startswith("IG_", na=False).sum()),
     228),
    ('DE-9', 'immunoglobulin median log2 fold change',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(float(sig()[sig().gene_type.str.startswith("IG_", na=False)].log2FC.median()), 2),
     2.51),
    ('DE-10', 'TP53 log2 fold change',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(float(gene("TP53").log2FC), 2),
     0.55),
    ('DE-11', 'KRAS log2 fold change',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(float(gene("KRAS").log2FC), 2),
     0.63),
    ('DE-12', 'SFTPC log2 fold change',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(float(gene("SFTPC").log2FC), 2),
     -4.68),
    ('DE-13', 'AGER log2 fold change',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(float(gene("AGER").log2FC), 2),
     -4.99),
    ('DE-14', 'FAM83A log2 fold change',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(float(gene("FAM83A").log2FC), 2),
     6.82),
    ('DE-15', 'CDKN2A log2 fold change',
     'results/tables/LUAD_DEG_results.csv',
     lambda: round(float(gene("CDKN2A").log2FC), 2),
     3.6),
    ('DE-16', 'paired-sample sign concordance (%)',
     'results/tables/LUAD_DEG_paired_sensitivity.csv',
     lambda: round(100 * float((np.sign(tbl("results/tables/LUAD_DEG_paired_sensitivity.csv").mean_log2FC_paired) == np.sign(tbl("results/tables/LUAD_DEG_paired_sensitivity.csv").log2FC)).mean()), 1),
     98.1),
    ('DE-17', 'paired-sample still significant (%)',
     'results/tables/LUAD_DEG_paired_sensitivity.csv',
     lambda: round(100 * float((tbl("results/tables/LUAD_DEG_paired_sensitivity.csv").wilcoxon_padj < 0.05).mean()), 1),
     91.6),
    ('ENR-1', 'ORA terms, higher in tumour',
     'results/tables/gsea_vs_ora_comparison.csv',
     lambda: int(cvdir("UP").ora_significant.sum()),
     64),
    ('ENR-2', 'ORA terms higher in tumour corroborated by GSEA',
     'results/tables/gsea_vs_ora_comparison.csv',
     lambda: int(cvdir("UP").in_both.sum()),
     29),
    ('ENR-3', 'ORA terms, lower in tumour',
     'results/tables/gsea_vs_ora_comparison.csv',
     lambda: int(cvdir("DOWN").ora_significant.sum()),
     127),
    ('ENR-4', 'ORA terms lower in tumour corroborated by GSEA',
     'results/tables/gsea_vs_ora_comparison.csv',
     lambda: int(cvdir("DOWN").in_both.sum()),
     86),
    ('ENR-5', 'histone-cluster genes in the query set',
     'results/tables/histone_genes_identified.csv',
     lambda: int(tbl("results/tables/histone_genes_identified.csv").in_UP_query.sum()),
     34),
    ('PPI-1', 'highest node degree',
     'results/tables/LUAD_hub_genes.csv',
     lambda: int(tbl("results/tables/LUAD_hub_genes.csv").sort_values("rank").degree.iloc[0]),
     9),
    ('MUT-1', 'total somatic variants',
     'results/tables/LUAD_variant_classification.csv',
     lambda: int(tbl("results/tables/LUAD_variant_classification.csv")["count"].sum()),
     194729),
    ('MUT-2', 'Missense_Mutation share (%)',
     'results/tables/LUAD_variant_classification.csv',
     lambda: round(100 * vclass("Missense_Mutation") / int(tbl("results/tables/LUAD_variant_classification.csv")["count"].sum()), 1),
     64.8),
    ('MUT-3', 'Silent share (%)',
     'results/tables/LUAD_variant_classification.csv',
     lambda: round(100 * vclass("Silent") / int(tbl("results/tables/LUAD_variant_classification.csv")["count"].sum()), 1),
     21.7),
    ('MUT-4', 'Nonsense_Mutation share (%)',
     'results/tables/LUAD_variant_classification.csv',
     lambda: round(100 * vclass("Nonsense_Mutation") / int(tbl("results/tables/LUAD_variant_classification.csv")["count"].sum()), 1),
     5.4),
    ('MUT-5', 'TTN CDS length (bp)',
     'results/tables/mutation_gene_length_and_selection.csv',
     lambda: int(glen("TTN", "cds_length_bp")),
     103053),
    ('MUT-6', 'TP53 CDS length (bp)',
     'results/tables/mutation_gene_length_and_selection.csv',
     lambda: int(glen("TP53", "cds_length_bp")),
     1182),
    ('MUT-7', 'TTN nonsynonymous:synonymous ratio',
     'results/tables/mutation_gene_length_and_selection.csv',
     lambda: round(float(glen("TTN", "nonsyn_syn_ratio")), 2),
     3.51),
    ('MUT-8', 'MUC16 nonsynonymous:synonymous ratio',
     'results/tables/mutation_gene_length_and_selection.csv',
     lambda: round(float(glen("MUC16", "nonsyn_syn_ratio")), 2),
     3.06),
    ('MUT-9', 'TP53 nonsynonymous:synonymous ratio',
     'results/tables/mutation_gene_length_and_selection.csv',
     lambda: round(float(glen("TP53", "nonsyn_syn_ratio")), 2),
     107.0),
    ('MUT-10', 'KEAP1 nonsynonymous:synonymous ratio',
     'results/tables/mutation_gene_length_and_selection.csv',
     lambda: round(float(glen("KEAP1", "nonsyn_syn_ratio")), 2),
     101.0),
    ('MUT-11', 'cohort nonsynonymous:synonymous baseline',
     'results/tables/mutation_length_bias_summary.csv',
     lambda: round(float(tbl("results/tables/mutation_length_bias_summary.csv").iloc[0].cohort_nonsyn_fraction / (1 - tbl("results/tables/mutation_length_bias_summary.csv").iloc[0].cohort_nonsyn_fraction)), 2),
     3.47),
    ('MUT-12', 'genes under selection at FDR 0.05',
     'results/tables/mutation_length_bias_summary.csv',
     lambda: int(tbl("results/tables/mutation_length_bias_summary.csv").iloc[0].genes_selected_fdr05),
     10),
    ('MUT-13', 'median tumour mutational burden (per Mb)',
     'results/tables/LUAD_TMB.csv',
     lambda: round(float(tbl("results/tables/LUAD_TMB.csv").TMB_per_Mb_UNION.median()), 2),
     4.26),
    ('MUT-14', 'hypermutator threshold, 90th percentile (per Mb)',
     'results/tables/LUAD_TMB.csv',
     lambda: round(float(np.percentile(tbl("results/tables/LUAD_TMB.csv").TMB_per_Mb_UNION, 90)), 2),
     13.95),
    ('MUT-15', 'hypermutated patients',
     'results/tables/LUAD_TMB.csv',
     lambda: int(tbl("results/tables/LUAD_TMB.csv").hypermutated_UNION.sum()),
     56),
    ('MET-1', 'hypermethylated probes',
     'results/tables/LUAD_methylation_summary.csv',
     lambda: int(metsum("Hypermethylated")),
     12456),
    ('MET-2', 'hypomethylated probes',
     'results/tables/LUAD_methylation_summary.csv',
     lambda: int(metsum("Hypomethylated")),
     8365),
    ('MET-3', 'promoter hypermethylated:hypomethylated ratio',
     'results/tables/LUAD_methylation_dmp.csv.gz',
     lambda: round(float(dmpratio("promoter")), 2),
     2.63),
    ('MET-4', 'gene_body hypermethylated:hypomethylated ratio',
     'results/tables/LUAD_methylation_dmp.csv.gz',
     lambda: round(float(dmpratio("gene_body")), 2),
     0.82),
    ('MET-5', 'intergenic hypermethylated:hypomethylated ratio',
     'results/tables/LUAD_methylation_dmp.csv.gz',
     lambda: round(float(dmpratio("intergenic")), 2),
     0.86),
    ('MET-6', 'tumour probes rejecting normality (%)',
     'results/tables/methylation_assumption_checks.csv',
     lambda: round(100 * float(tbl("results/tables/methylation_assumption_checks.csv").set_index("check").loc["normality_tumor", "fraction_rejecting_p05"]), 1),
     87.0),
    ('INT-1', 'tumours with both assays',
     'results/tables/integration_summary.csv',
     lambda: int(isum("matched_tumour_patients")),
     455),
    ('INT-2', 'promoter genes tested',
     'results/tables/integration_summary.csv',
     lambda: int(isum("promoter_genes_tested")),
     18762),
    ('INT-3', 'promoter median rho',
     'results/tables/integration_summary.csv',
     lambda: round(float(isum("promoter_median_rho")), 3),
     -0.095),
    ('INT-4', 'promoter correlations negative (%)',
     'results/tables/integration_summary.csv',
     lambda: round(float(isum("promoter_pct_negative")), 1),
     71.3),
    ('INT-5', 'FDR-significant inverse correlations',
     'results/tables/integration_summary.csv',
     lambda: int(isum("promoter_fdr_sig_negative")),
     9105),
    ('INT-6', 'gene-body median rho',
     'results/tables/integration_summary.csv',
     lambda: round(float(isum("genebody_median_rho")), 3),
     0.03),
    ('INT-7', 'permuted median rho',
     'results/tables/integration_summary.csv',
     lambda: round(float(isum("permuted_median_rho")), 3),
     0.003),
    ('SUR-1', 'survival cohort size',
     'results/tables/survival_curated_panel.csv',
     lambda: int(svfit().n.iloc[0]),
     504),
    ('SUR-2', 'deaths',
     'results/tables/survival_curated_panel.csv',
     lambda: int(svfit().events.iloc[0]),
     182),
    ('SUR-3', 'KRAS age-adjusted hazard ratio',
     'results/tables/survival_curated_panel.csv',
     lambda: round(float(svgene("KRAS").cox_age_HR), 2),
     1.4),
    ('SUR-4', 'KRAS age-adjusted adjusted p',
     'results/tables/survival_curated_panel.csv',
     lambda: round(float(svgene("KRAS").cox_age_padj), 3),
     0.016),
    ('SUR-5', 'KRAS stage-adjusted hazard ratio',
     'results/tables/survival_curated_panel.csv',
     lambda: round(float(svgene("KRAS").cox_agestage_HR), 2),
     1.32),
    ('SUR-6', 'minimum detectable hazard ratio at 80% power',
     'results/tables/survival_power.csv',
     lambda: round(float(mindetectable()), 2),
     1.51),
    ('SUR-7', 'proportional-hazards tests run',
     'results/tables/survival_ph_diagnostics.csv',
     lambda: int(len(tbl("results/tables/survival_ph_diagnostics.csv"))),
     75),
    ('SUR-8', 'proportional-hazards tests passed',
     'results/tables/survival_ph_diagnostics.csv',
     lambda: int(len(tbl("results/tables/survival_ph_diagnostics.csv")) - tbl("results/tables/survival_ph_diagnostics.csv")["PH_violation_p_lt_0.05"].sum()),
     73),
    ('RUL-1', 'C1 strict differential expression',
     'results/tables/survival_convergence_rule_accounting.csv',
     lambda: int(rule("C1_strict_DE")),
     1927),
    ('RUL-2', 'C1 and C2',
     'results/tables/survival_convergence_rule_accounting.csv',
     lambda: int(rule("C1_and_C2")),
     15),
    ('RUL-3', 'C1 and C2 and C3',
     'results/tables/survival_convergence_rule_accounting.csv',
     lambda: int(rule("C1_C2_C3")),
     0),
]

TOL = 1e-9


def log(msg: str = "") -> None:
    print(msg, flush=True)


def main() -> int:
    log("=" * 78)
    log("Validating the deposited tables against the values reported in the paper")
    log("=" * 78)
    log(f"{len(CHECKS)} quantities\n")

    passed, failed, errored = 0, [], []
    for cid, desc, src, fn, expected in CHECKS:
        try:
            got = fn()
        except Exception:
            errored.append((cid, desc, src, traceback.format_exc().strip().split("\n")[-1]))
            log(f"  ERROR  [{cid}] {desc}  ({src})")
            continue
        if isinstance(expected, int):
            ok = int(got) == expected
        else:
            ok = abs(float(got) - float(expected)) < TOL
        if ok:
            passed += 1
            log(f"  ok     [{cid}] {desc} = {expected}")
        else:
            failed.append((cid, desc, src, expected, got))
            log(f"  FAIL   [{cid}] {desc}: paper reports {expected}, tables give {got}")

    log("\n" + "=" * 78)
    log(f"passed {passed}/{len(CHECKS)}")
    if failed:
        log(f"\n{len(failed)} value(s) no longer match the paper:")
        for cid, desc, src, exp, got in failed:
            log(f"  [{cid}] {desc}")
            log(f"        source   : {src}")
            log(f"        reported : {exp}")
            log(f"        computed : {got}")
    if errored:
        log(f"\n{len(errored)} check(s) could not run:")
        for cid, desc, src, err in errored:
            log(f"  [{cid}] {desc} ({src}): {err}")
        log("  a missing source table usually means an earlier pipeline step has not")
        log("  been run; docs/workflow.md gives the execution order.")
    if not failed and not errored:
        log("\nEvery reported value is reproduced by the deposited tables.")
    return 1 if (failed or errored) else 0


if __name__ == "__main__":
    sys.exit(main())
