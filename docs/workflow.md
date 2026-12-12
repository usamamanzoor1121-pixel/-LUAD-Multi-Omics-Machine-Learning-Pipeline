# Analysis workflow

The pipeline is 20 scripts in `scripts/`, numbered in execution order. Each
script is self-contained, states its inputs and outputs in its own docstring,
and writes a log to `results/logs/`. Run them from the repository root.

This document gives the dependency graph, says what each step decides, and maps
each reported finding to the step that produces it.

---

## Dependency graph

```
00 build_manifests ─────────────────────────────┐
     │ data/manifests/                          │ (clinical_cases.csv)
     ▼                                          │
01 download_cohort                              │
     │ data/raw/{rnaseq,mutations,methylation}/  │
     ├──────────────┬──────────────┬─────────────┤
     ▼              ▼              ▼             │
02 mutation      03 expression  13 methylation   │
   table            matrix         analysis      │
     │              │                │           │
     ▼              ▼                │           │
11 TMB           04 DE (python)      │           │
12 selection       │   │             │           │
                   │   ├─ 05 DE (R) ─┴─ 06 compare implementations
                   │   │
                   │   ├─ 07 non-coding and lineage
                   │   │
                   │   ├─ 08 fetch genesets ─ 09 network + ORA + GSEA
                   │   │                         │
                   │   │                         ├─ 10 enrichment diagnostics
                   │   │                         │
                   │   │                         └─ 16 candidate rule accounting
                   │   │                               ▲
                   │   └───────────────────────────────┤
                   │                                   │
                   ├─ 14 methylation × expression  ◄── 13
                   │
                   └─ 15 survival  ◄──────────────── clinical_cases.csv
                          │
                          └─ 16 candidate rule accounting

  all of the above ──► 17 figures ──► 18 tables ──► 19 validate
```

Steps 05 and 06 are optional: they exist to compare two implementations of the
same model and affect no other result. Everything else is required.

---

## The steps

### Data acquisition

**`00_build_manifests.py`** — queries the GDC for the TCGA-LUAD project and
writes the file manifests and the clinical case table. Nothing is downloaded
except metadata.

The outputs are committed. That is the point: a manifest pinned in version
control fixes the cohort, so the study does not silently change when the GDC
adds or revises files. Re-run this step only if you intend to analyse a
different snapshot of the project, and expect the cohort counts to change if
you do.

*Writes* `data/manifests/clinical_cases.csv`, `manifest_rnaseq.csv`,
`manifest_mutations.csv`, `manifest_methylation.csv`

**`01_download_cohort.py`** — fetches the payloads the manifests name: 601
RNA-seq STAR-Counts files, 1,236 per-aliquot masked MAF files, 507 HM450
SeSAMe beta-value files. Each download is verified against its manifest MD5 and
the step is resumable, so an interrupted run continues rather than restarting.

*Reads* `data/manifests/` → *writes* `data/raw/`,
`results/tables/download_status.csv`

### Preprocessing

**`02_build_mutation_table.py`** — parses every MAF file into one variant table
keyed by patient, then computes per-gene mutation frequency as the percentage of
patients with at least one non-synonymous variant, plus the distribution of
variant classifications. The non-synonymous classes are listed explicitly in the
code.

A first-pass mutational burden is written as a processed intermediate only. It
sums variants across every aliquot, which double-counts patients sequenced more
than once; step 11 is the burden the paper reports.

*Writes* `data/processed/LUAD_mutations_combined.csv.gz`,
`results/tables/LUAD_variant_classification.csv`,
`results/tables/LUAD_mutation_frequencies.csv`

**`03_build_expression_matrix.py`** — assembles the STAR-Counts files into a
count matrix and a TPM matrix, resolves gene identifiers to symbols and
biotypes from the GENCODE annotation shipped with the GDC files, pairs tumour
and normal samples by patient, and applies the expression filter.

Resolving the biotype here is what makes the central decomposition possible
later: without it, a differential-expression table cannot be split into
protein-coding, lncRNA, immunoglobulin and pseudogene fractions.

*Writes* `data/processed/LUAD_raw_counts.csv`, `LUAD_tpm.csv`,
`gene_annotation.csv`, `rnaseq_sample_metadata.csv`, `paired_patients.csv`,
`gene_count_filter.csv`, `results/tables/matrix_build_report.csv`

### Transcriptomics

**`04_differential_expression.py`** — tumour versus adjacent normal with
pydeseq2 (negative-binomial GLM, Wald test, Benjamini–Hochberg correction).
Results are broken down by gene biotype, and a paired sensitivity analysis is
run on the 58 patients with a matched pair (Wilcoxon signed-rank on
within-patient differences) to show that the unpaired contrast is not an artefact
of using unmatched normals.

*Writes* `results/tables/LUAD_DEG_results.csv`,
`LUAD_DEG_paired_sensitivity.csv`, `deg_biotype_breakdown.csv`,
`data/processed/LUAD_log2_normalized.csv`

**`05_differential_expression_R.R`** *(optional, needs R + DESeq2)* — the same
model via the reference R implementation, on the same matrix, design and filter,
with defaults on both sides.

*Writes* `results/tables/LUAD_DEG_results_R_DESeq2.csv`

**`06_compare_implementations.py`** *(needs step 05)* — quantifies the agreement
between the two implementations on the quantities the conclusions rest on: fold
change, test statistic, significance calls, and the fold-change-ranked selection
that feeds the network step. pydeseq2's own documentation says it yields similar
but not identical results to R DESeq2; this step measures that on these data
rather than assuming it.

*Writes* `results/tables/pydeseq2_vs_Rdeseq2_summary.csv`,
`pydeseq2_vs_Rdeseq2_comparison.csv`, `pydeseq2_vs_Rdeseq2_disagreements.csv`

**`07_noncoding_and_lineage.py`** — two questions about the non-protein-coding
majority of the signal.

Part A checks the differentially expressed lncRNAs against a
literature-curated panel assembled in advance, and reports panel members that
were testable but not significant and those that failed the expression filter
alongside those recovered, so absence of a result is distinguishable from
absence of expression.

Part B asks where the immunoglobulin signal comes from, by correlating a
per-tumour immunoglobulin score against B-lineage, plasma-cell, T-cell,
epithelial, endothelial, fibroblast and myeloid marker panels across tumours.
This is a correlational test in bulk tissue: it can show that a signal
co-varies with one lineage more than another, and cannot establish cellular
composition.

*Writes* `results/tables/lncrna_known_luad_panel.csv`,
`lncrna_significant_top.csv`, `immunoglobulin_marker_correlations.csv`,
`immunoglobulin_marker_de_status.csv`

### Enrichment and interaction network

**`08_fetch_genesets.py`** — downloads the KEGG and GO Biological Process GMT
definitions once and archives them verbatim with SHA-256 checksums, byte and
term counts, and retrieval timestamps.

Enrichr serves whatever build is current, so enrichment that queries it live is
not reproducible. Everything downstream reads the archived copies. Deleting a
`.gmt` forces a refresh, which will change the checksum and, legitimately, the
results.

*Writes* `results/genesets/*.gmt`, `results/genesets/genesets_provenance.csv`

**`09_enrichment_and_network.py`** — builds the protein-interaction network from
STRING at a pinned release (12.5, addressed at its version-stable host, required
score 700) and records the release identifier; then runs hypergeometric
over-representation with an explicit background, and rank-based GSEA on the
DESeq2 Wald statistic.

ORA depends on a significance cutoff and on the choice of background; GSEA
depends on neither. Running both is the standard way to separate a robust
pathway signal from an artefact of how the gene list was composed.

*Writes* `results/tables/LUAD_ppi_edges.csv`, `LUAD_hub_genes.csv`,
`LUAD_string_id_mapping.csv`, `ppi_candidate_pool.csv`,
`LUAD_pathway_enrichment.csv`, `gsea_KEGG_2021_Human.csv`,
`gsea_GO_Biological_Process_2023.csv`, `string_version_used.txt`

**`10_enrichment_diagnostics.py`** — two diagnostics on the enrichment result.
First, term-by-term concordance between ORA and GSEA. Second, a gene-family
dependence test: each significant term is re-tested with the
replication-dependent histone cluster genes removed, which identifies terms whose
significance rests entirely on one co-regulated family rather than on a pathway.

*Writes* `results/tables/gsea_vs_ora_comparison.csv`,
`histone_genes_identified.csv`, `enrichment_histone_depletion.csv`

### Mutation

**`11_tumour_mutational_burden.py`** — burden per patient, aggregated across
sequencing aliquots. Patients can contribute several barcodes for one specimen,
and summing across them counts the same mutation more than once. Burden is
computed on primary-tumour barcodes as the union of unique variant calls (keyed
on chromosome, position, reference and alternate allele), expressed per 38 Mb.
The hypermutator threshold is the empirical 90th percentile of this cohort, not
a panel-derived cut-point.

All three candidate aggregation policies are computed side by side and written
out together, so the effect of the choice is visible rather than hidden:
`ALL_ALIQUOTS`, `ONE_ALIQUOT`, `UNION`. Downstream steps read
`TMB_per_Mb_UNION`.

*Writes* `results/tables/LUAD_TMB.csv`, `tmb_multi_barcode_diagnostics.csv`,
`tmb_multi_barcode_policy_comparison.csv`

**`12_selection_and_length.py`** — tests whether a gene's mutation frequency
reflects selection or simply its size as a target. Coding-sequence length is
derived per gene, and each gene's ratio of non-synonymous to synonymous variants
is tested against the cohort-wide ratio with a one-sided binomial test and
Benjamini–Hochberg correction. The synonymous count is the gene's own internal
neutral baseline, which is why the test can separate the two explanations that
frequency alone cannot. This is not MutSigCV and does not model covariates such
as replication timing.

*Writes* `results/tables/mutation_gene_length_and_selection.csv`,
`mutation_length_bias_summary.csv`, `gene_cds_lengths.csv`

### Methylation

**`13_methylation_analysis.py`** — differential methylation, tumour versus
adjacent normal. Probes missing in more than 10% of samples are excluded; the
stricter complete-case rule is also reported, because complete-case retention
falls as cohort size grows and would confound probe quality with cohort size.
Testing is on M-values with a Welch *t*-test, with a Mann–Whitney U test as a
distributional check, and effect size reported as the difference in mean beta.
Probes are annotated to genes and stratified by position relative to the
transcription start site using the Zhou laboratory HM450 hg38 manifest
(GENCODE v41).

Memory is bounded by processing probes in blocks of 40,000, which keeps the step
inside roughly 2.3 GB.

*Writes* `results/tables/LUAD_methylation_dmp.csv.gz`,
`LUAD_methylation_summary.csv`, `methylation_gene_level.csv`,
`methylation_assumption_checks.csv`, `methylation_sample_metadata.csv`,
and the tumour beta matrices step 14 consumes

### Integration

**`14_methylation_expression.py`** — in the 455 patients with both assays,
promoter methylation is correlated with expression of the same gene across
tumours (Spearman, Benjamini–Hochberg).

Two controls make the result interpretable rather than merely suggestive. A
positional control repeats the correlation on gene-body probes of the same
genes, where the relationship should not hold in the same direction. A
permutation control shuffles sample labels, which should abolish the effect
entirely. Both are reported next to the primary result.

*Writes* `results/tables/integration_summary.csv`,
`integration_gene_methylation_expression.csv`,
`integration_hypermethylated_vs_DE.csv`

### Survival

**`15_survival_analysis.py`** — overall survival for a literature-curated
candidate panel: log-rank on a median expression split, Cox adjusted for age,
and Cox adjusted for age and AJCC pathologic stage. Stage is the dominant
prognostic factor in lung adenocarcinoma, so the age-only estimate is reported
alongside the stage-adjusted one rather than instead of it.

Because stage-adjusted models are restricted to patients with documented stage,
an age-only model is also fitted on that same restricted set, which separates the
effect of adjusting for stage from the effect of the restriction itself.
Proportional-hazards assumptions are tested, and the minimum detectable hazard
ratio at this cohort's event count is reported so that a null result is a
quantified null rather than an absence of evidence.

*Writes* `results/tables/survival_curated_panel.csv`, `survival_cohort.csv`,
`survival_power.csv`, `survival_ph_diagnostics.csv`

**`16_candidate_rule_accounting.py`** — per-criterion accounting for the
three-part convergence rule specified before the survival analysis (strict
differential expression; highest-degree network genes; curated candidate list).
The rule returned no candidates, and a zero-candidate outcome says nothing
unless you can see where the intersection closes. Each criterion, each pairwise
intersection and the triple intersection are counted, and the
differential-expression status of all 15 curated genes is written out with the
reason each one fails where it does.

*Writes* `results/tables/survival_convergence_rule_accounting.csv`,
`survival_curated_gene_de_status.csv`

### Outputs and validation

**`17_figures.py`** — Figures 1–8, as 300 dpi PNG and vector PDF, using the
Okabe–Ito colourblind-safe palette.

**`18_tables.py`** — the paper's Table 1 (what was retrieved and what was
analysed, by assay) and Table 2 (clinical characteristics of the analysed
cohort), as CSV and Markdown.

**`19_validate_results.py`** — recomputes all 68 reported quantities from the
committed tables and compares each against the published value. Runs on a fresh
clone with no data download. See `docs/reproducibility.md`.

---

## Findings mapped to steps

| Finding | Produced by |
|---|---|
| 57.5% of differentially expressed features are protein-coding | 04 |
| 1,466 lncRNAs, 228 immunoglobulin segments, all higher in tumour | 04, 07 |
| Immunoglobulin signal tracks plasma cells, not epithelium | 07 |
| Only 29 of 64 up-regulated ORA terms corroborated by GSEA | 09, 10 |
| Three KEGG terms depend entirely on 34 histone genes | 10 |
| Mutation frequency scales with coding length | 12 |
| TP53 and KEAP1 under selection; TTN and MUC16 not | 12 |
| Burden inflated by replicate aliquots in 26 patients | 11 |
| Promoters hypermethylation-biased, gene bodies not | 13 |
| Promoter methylation inversely related to expression | 14 |
| Positional and permutation controls hold | 13, 14 |
| Candidate rule structurally uninformative | 16 |
| Null survival results, with minimum detectable effect | 15 |
| pydeseq2 and R DESeq2 agree on every reported conclusion | 05, 06 |
