# Resolving the Composition of Bulk Molecular Signals in Lung Adenocarcinoma

**Transcriptomic, epigenomic and mutational analysis of the complete TCGA lung
adenocarcinoma cohort.**

This repository holds the analysis code, the derived result tables, the figures
and the file-level data provenance for the study above. The pipeline runs end to
end from the committed GDC manifests, and every number reported in the paper is
reproduced by the tables in `results/` — a check you can run yourself in one
command (see [Validating the deposited results](#validating-the-deposited-results)).

Authors: Usama Manzoor¹, Ayesha Khalid², Haseeb Raza³, Malik Ahsan Ali⁴,
Yulia A. Medvedeva⁵

¹ Jinnah Sindh Medical University, Karachi, Pakistan ·
² Government College University, Lahore, Pakistan ·
³ University of Agriculture, Faisalabad, Pakistan ·
⁴ Muhammad Ali Jinnah University, Karachi, Pakistan

---

## What the study asks

A molecular profile of bulk tumour tissue is a composite measurement. A
differential-expression result mixes gene biotypes and cell types; a
mutation-frequency ranking mixes genes of very different coding length; a
pathway annotation mixes genes belonging to several unrelated sets; and a
methylation change means different things in a promoter and in a gene body.

This analysis decomposes each of those readouts into the components that
generate it, and asks what survives the decomposition. The result is not a new
biomarker — none is proposed — but a recalibration of what several standard
readouts actually show in lung adenocarcinoma.

## Cohort

The complete open-access TCGA-LUAD cohort, by assay:

| Assay | Tumours | Adjacent normals | Patients |
|---|---|---|---|
| RNA sequencing (STAR-Counts) | 517 | 59 | 518 |
| Somatic mutation (masked MAF) | — | — | 557 |
| DNA methylation (Illumina HM450) | 458 | 32 | — |

58 patients contribute a matched tumour–normal RNA-seq pair, used for a
paired sensitivity analysis. 455 patients have both expression and methylation
data, and these are the patients used for the integration analysis. Survival
models are fitted on 504 patients with usable follow-up (182 deaths).

## Headline findings

- **Most of the differential-expression signal is not protein-coding.** Of 5,075
  differentially expressed features, 2,918 (57.5%) are protein-coding; 1,466 are
  lncRNAs and 228 are immunoglobulin segments, all higher in tumour.
- **The immunoglobulin signal is infiltrating cells, not tumour cells.** It
  tracks plasma-cell markers (MZB1 ρ = +0.95) and correlates *negatively* with
  epithelial markers (EPCAM ρ = −0.21).
- **Three enriched KEGG terms rested entirely on one gene family.** They depend
  on 34 replication-dependent histone genes and lose all significance when those
  are excluded. Of 64 over-represented terms in the up-regulated set, only 29 are
  corroborated by rank-based GSEA.
- **Mutation frequency scales with coding length.** TTN is 103,053 bp of coding
  sequence against TP53's 1,182 bp. Tested against a within-gene synonymous
  baseline (cohort ratio 3.47:1), TP53 (107:1), KEAP1 (101:1) and eight other
  genes show excess non-synonymous burden; TTN (3.51:1) and MUC16 (3.06:1) do
  not.
- **Methylation direction depends on position.** Promoters are
  hypermethylation-biased (2.63:1) while gene bodies (0.82:1) and intergenic
  regions (0.86:1) are hypomethylation-biased.
- **Promoter methylation and expression are inversely related, and the control
  analyses hold.** Median ρ = −0.095 across 18,762 genes, 9,105
  FDR-significant; gene-body probes of the same genes give the opposite sign
  (+0.030), and label permutation abolishes the effect (+0.003).

Figures 1–8 in `results/figures/` and the tables in `results/tables/` carry the
full results. `docs/workflow.md` maps each finding to the script that produces it.

## Repository layout

```
scripts/            the analysis, in execution order (see docs/workflow.md)
  data_acquisition/   00  GDC manifests and clinical records
                      01  download the payloads
  preprocessing/      02  somatic variant table
                      03  RNA-seq count matrix
  transcriptomics/    04  differential expression (pydeseq2)
                      05  differential expression (reference R DESeq2)
                      06  agreement between the two implementations
                      07  non-coding fraction and cell-lineage origin
  enrichment/         08  fetch and archive gene-set definitions
                      09  interaction network, over-representation, GSEA
                      10  enrichment diagnostics and gene-family dependence
  mutation/           11  tumour mutational burden
                      12  coding length and synonymous-baseline selection
  methylation/        13  differential methylation by genomic position
  integration/        14  promoter methylation versus expression
  survival/           15  survival models, power and diagnostics
                      16  per-criterion accounting for the candidate rule
  outputs/            17  figures
                      18  summary tables
  validation/         19  check the tables against the reported values

data/
  manifests/        GDC file manifests and the clinical case table.
                    These define the cohort and are the provenance record.
  processed/        small derived metadata that is committed; the large
                    matrices are rebuilt by the pipeline and gitignored
  raw/              downloaded GDC payloads (gitignored; fetched by step 01)
  annotation/       third-party array annotation (gitignored; fetched by step 13)

results/
  tables/           all derived result tables, including the paper's Tables 1-2
  figures/          Figures 1-8, as PNG (300 dpi) and PDF
  genesets/         archived gene-set definitions with SHA-256 checksums
  logs/             the execution log of every step, as run

docs/               workflow, data availability, reproducibility
environment/        pinned dependencies and the recorded software environment
```

## Reproducing the analysis

### 1. Environment

```bash
git clone https://github.com/usamamanzoor1121-pixel/-LUAD-Multi-Omics-Machine-Learning-Pipeline.git
cd -LUAD-Multi-Omics-Machine-Learning-Pipeline
python3 -m pip install -r environment/requirements.txt
```

Python 3.10 or later. One step also needs R with Bioconductor DESeq2; it is
optional and `environment/software_versions.txt` says what it affects. No GPU is
needed. The heaviest step peaks at roughly 2.3 GB of memory.

### 2. Download the data

The GDC payloads are not committed — they are large, the NCI Genomic Data
Commons distributes them, and the committed manifests specify them exactly,
file by file, with checksums.

```bash
python3 scripts/data_acquisition/00_build_manifests.py   # refresh the manifests (optional)
python3 scripts/data_acquisition/01_download_cohort.py   # fetch the payloads
```

Step 00 re-queries the GDC. You do not have to run it: the manifests it produces
are already committed, which is what makes the cohort definition fixed rather
than dependent on the state of the API on the day you run it. Step 01 is
resumable and verifies each file against its manifest MD5.

The three manifests list 601 RNA-seq, 1,236 mutation and 507 methylation files,
about 8.7 GB in total — methylation is 6.3 GB of it. The derived matrices add
roughly 0.6 GB, so allow about 10 GB of free disk. On a 1 MB/s connection the
download takes a few hours; it can be interrupted and resumed.

### 3. Run the pipeline

```bash
python3 scripts/preprocessing/02_build_mutation_table.py
python3 scripts/preprocessing/03_build_expression_matrix.py
python3 scripts/transcriptomics/04_differential_expression.py
Rscript  scripts/transcriptomics/05_differential_expression_R.R   # optional
python3 scripts/transcriptomics/06_compare_implementations.py     # needs step 05
python3 scripts/transcriptomics/07_noncoding_and_lineage.py
python3 scripts/enrichment/08_fetch_genesets.py
python3 scripts/enrichment/09_enrichment_and_network.py
python3 scripts/enrichment/10_enrichment_diagnostics.py
python3 scripts/mutation/11_tumour_mutational_burden.py
python3 scripts/mutation/12_selection_and_length.py
python3 scripts/methylation/13_methylation_analysis.py
python3 scripts/integration/14_methylation_expression.py
python3 scripts/survival/15_survival_analysis.py
python3 scripts/survival/16_candidate_rule_accounting.py
python3 scripts/outputs/17_figures.py
python3 scripts/outputs/18_tables.py
```

Run them from the repository root, in this order — each step reads what the
earlier ones wrote. Every script states its inputs and outputs in its own
docstring, and `docs/workflow.md` gives the dependency graph and the reasoning
behind each step. The log of each step as it was actually run is in
`results/logs/`, so you can compare your run against the published one line by
line.

### Validating the deposited results

```bash
python3 scripts/validation/19_validate_results.py
```

This recomputes all 68 quantities the paper reports from the committed tables and
compares each against the published value, exiting non-zero if any has moved. It
works on a fresh clone, with no data download and no pipeline run, because the
tables it reads are committed. If you do re-run the pipeline, run it again: it
will tell you precisely which quantity changed, in which table, and by how much.

It is a consistency check on the deposited results, not a unit-test suite. This
repository does not contain per-function tests for the analysis scripts.

## Data availability

All primary data are from the open-access tier of the NCI Genomic Data Commons
(project TCGA-LUAD) and were obtained through the GDC API. No controlled-access
data were used, and no individual-level patient data are redistributed here: the
repository contains file manifests, derived summary tables, and the clinical case
table as released in the open-access tier. See `docs/data_availability.md` for
the exact scope, the GDC data-use terms and how to cite TCGA.

## Citation

The associated paper is not yet published, and this work has no DOI. To cite the
code and derived tables, use `CITATION.cff` (GitHub renders it under *Cite this
repository*). This README and the citation file will be updated with the
publication reference once one exists.

## Licence

Code and documentation: MIT (see `LICENSE`). The licence does not extend to the
underlying TCGA data, which remain subject to NCI Genomic Data Commons policy,
nor to the archived third-party gene-set definitions and annotation, which remain
under their providers' licences. `docs/data_availability.md` sets out the scope
precisely.

## Ethics

This study is a secondary analysis of publicly available, de-identified
open-access TCGA data and did not require institutional review board approval.

## A note on provenance

The paper is a standalone study of the complete cohort and should be read as
such. This repository, however, has a history: earlier commits contain an
unrelated, simulated pipeline whose outputs were never part of this study, and
whose README described methods this analysis does not use. Those files have been
removed in the commit that introduced the present contents, and the commit
history has deliberately been left intact rather than rewritten. Nothing under
`scripts/`, `data/`, `results/`, `docs/` or `environment/` derives from that
earlier material; everything here was produced by the pipeline documented above,
from TCGA data, and the validation step above lets you confirm that for yourself.
