# Execution logs

One log per pipeline step, as the step was actually run to produce the
deposited results. They record the counts, parameters, intermediate
diagnostics and wall-clock timings of the published run, so a re-run can be
compared against it line by line rather than only at the level of final
numbers.

`docs/workflow.md` gives the execution order these correspond to.

## What was redacted, and why

The logs are the record of the published run and their content is kept. Three
mechanical substitutions were applied before publication. **No value, count,
parameter or timing was altered.**

### 1. Filesystem paths

The analysis was run from a private working directory. Every absolute path was
replaced with `<repo>`, and the Windows interpreter path in one traceback with
`<python>`. Publishing a private filesystem layout serves no reader.

### 2. Directory layout

The analysis was developed in a different directory layout from the one this
repository publishes. Paths appearing in the logs were mapped to the release
layout, so a path in a log resolves to a real path here:

| In the development layout | In this repository |
|---|---|
| `extended/results/full/`, `extended/results/` | `results/tables/` |
| `corrections/results/` | `results/tables/` |
| `data/results/` | `results/tables/` |
| `data/processed/full/` | `data/processed/` |
| `extended/figures/v3/` | `results/figures/` |
| `extended/tables/v3/` | `results/tables/` |

### 3. Script and output names

The scripts were numbered differently while the analysis was being developed.
A log that announced itself as `E12` was produced by what this repository
publishes as `scripts/methylation/13_methylation_analysis.py`. The code is the
same; `docs/workflow.md` documents what each step does. The mapping applied:

| In the logs, originally | Release script |
|---|---|
| `01a_build_manifests.py` | `scripts/data_acquisition/00_build_manifests.py` |
| `03_mutation_analysis.py` | `scripts/preprocessing/02_build_mutation_table.py` |
| `E08a` | `scripts/transcriptomics/04_differential_expression.py` |
| `E08b` | `scripts/transcriptomics/05_differential_expression_R.R` |
| `E08c` | `scripts/transcriptomics/06_compare_implementations.py` |
| `E01` | `scripts/data_acquisition/01_download_cohort.py` |
| `E04` | `scripts/transcriptomics/07_noncoding_and_lineage.py` |
| `E07` | `scripts/preprocessing/03_build_expression_matrix.py` |
| `E09` | `scripts/survival/15_survival_analysis.py` |
| `E10` | `scripts/enrichment/09_enrichment_and_network.py` |
| `E11` | `scripts/mutation/12_selection_and_length.py` |
| `E12` | `scripts/methylation/13_methylation_analysis.py` |
| `E13` | `scripts/integration/14_methylation_expression.py` |
| `E17` | `scripts/enrichment/10_enrichment_diagnostics.py` |
| `E18` | `scripts/outputs/17_figures.py` |
| `E20` | `scripts/outputs/18_tables.py` |

Output files renamed for the release:

| Originally | In this repository |
|---|---|
| `LUAD_DEG_results_full_Rdeseq2.csv` | `LUAD_DEG_results_R_DESeq2.csv` |
| `download_full_cohort_status.csv` | `download_status.csv` |
| `gsea_full_` | `gsea_` |
| `E07_matrix_build_report.csv` | `matrix_build_report.csv` |
| `LUAD_TMB_corrected.csv` | `LUAD_TMB.csv` |
| `tmb_original_vs_corrected_multibarcode_patients.csv` | `tmb_multi_barcode_policy_comparison.csv` |

In addition, a `_full` or `_corrected` suffix on a result filename was dropped,
since this repository publishes one analysis of one cohort and the suffixes
distinguished nothing here.

### 4. One removed traceback

`00_build_manifests.log` ended in a `UnicodeEncodeError` traceback. It was
raised by the Windows console encoder on a decorative final `print`, after all
four output files had been written successfully — the row and byte counts
immediately above it in the log are the evidence of that. It affected no
output. It was removed because it carried the private interpreter and script
paths, and the log says at that point that it was removed and why.

## Two logs predate the release numbering

`00_build_manifests.log` and `02_build_mutation_table.log` come from the runs
that produced the committed manifests and the combined variant table. They were
not re-run for the release: re-running step 00 would re-query the live GDC and
could select a different set of files from the one the paper analysed. See
`docs/data_availability.md`.
