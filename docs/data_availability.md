# Data availability and provenance

## Primary data

All primary data analysed in this study are publicly available from the
**NCI Genomic Data Commons** Data Portal, project **TCGA-LUAD**, **open-access
tier**, and were obtained programmatically through the GDC API
(`https://api.gdc.cancer.gov`).

| Assay | GDC data type | Workflow | Files |
|---|---|---|---|
| RNA sequencing | Gene Expression Quantification | STAR - Counts | 601 |
| Somatic mutation | Masked Somatic Mutation | per-aliquot MAF, open access | 1,236 |
| DNA methylation | Methylation Beta Value | SeSAMe, Illumina HM450 | 507 |
| Clinical | case records | demographic, diagnoses, exposures, follow-up | 1 table |

**No controlled-access data were used.** The controlled-access tier of
TCGA-LUAD — which includes raw sequence data and individual-level genotypes —
is not accessed, referenced or redistributed anywhere in this repository or in
the analysis.

## What this repository contains, and what it does not

**Committed:**

- `data/manifests/` — the GDC file manifests, listing every analysed file with
  its identifier, size and MD5 checksum, plus the open-access clinical case
  table as released by the GDC.
- `data/processed/` — small derived metadata: the gene annotation, the
  expression filter mask, the sample metadata, the matched-pair list.
- `results/tables/` — derived result tables: summary statistics, test results,
  per-gene and per-probe test output, and the paper's Tables 1 and 2.
- `results/figures/` — the published figures.
- `results/genesets/` — archived third-party gene-set definitions with
  checksums.
- `results/logs/` — the execution log of every pipeline step as it was run.

**Not committed:**

- The GDC payloads themselves (`data/raw/`). They are roughly 8.7 GB, the GDC
  distributes them, and the committed manifests specify them exactly. Step 01 of
  the pipeline fetches them and verifies each against its manifest MD5.
- The large derived matrices (counts, TPM, log-normalised expression, the
  combined variant table, the beta-value matrices). These are rebuilt
  deterministically by the pipeline from `data/raw/`.
- Third-party array annotation (`data/annotation/`), downloaded by the
  methylation step.

**No individual-level patient data beyond the GDC open-access release are
redistributed here.** The clinical case table is the open-access release as
distributed by the GDC. The derived tables are gene-level, probe-level and
cohort-level summaries; where a table is keyed by patient barcode (tumour
mutational burden, the survival cohort), it contains only the open-access
clinical and derived variables the analysis used.

## Reproducing the data retrieval

```bash
python3 scripts/data_acquisition/00_build_manifests.py   # re-query the GDC (optional)
python3 scripts/data_acquisition/01_download_cohort.py   # fetch the payloads
```

Step 00 is optional and its outputs are already committed. This is deliberate: a
manifest under version control fixes the cohort definition, so the study does
not change when the GDC adds, revises or withdraws files. Re-running step 00
re-queries the live API and may therefore produce a different cohort from the one
the paper reports. If you re-run it, expect the cohort counts to change, and
re-run `scripts/validation/19_validate_results.py` to see exactly which reported
values are affected.

`results/tables/download_status.csv` records the outcome, byte count and attempt
count of every individual file download in the published run.

## Third-party resources

Each external resource is pinned to a named release, and the identifier is
recorded in the repository, so the analysis does not depend on the state of a
live service.

| Resource | Release used | Where recorded |
|---|---|---|
| STRING protein interactions | 12.5, version-stable host, score ≥ 700, species 9606 | `results/tables/string_version_used.txt` |
| Enrichr KEGG_2021_Human | archived GMT, SHA-256 recorded | `results/genesets/genesets_provenance.csv` |
| Enrichr GO_Biological_Process_2023 | archived GMT, SHA-256 recorded | `results/genesets/genesets_provenance.csv` |
| HM450 probe annotation | Zhou laboratory, hg38 manifest, GENCODE v41 | `environment/software_versions.txt` |

The gene-set definitions are committed in full. STRING's network is not
redistributed; its release identifier and query parameters are recorded so the
same query can be reissued.

## Data use and citation

TCGA data are subject to the **NCI Genomic Data Commons data-use policies**.
Users of the derived tables in this repository should follow the TCGA
publication and data-use guidelines and cite TCGA as the source of the primary
data:

> The Cancer Genome Atlas Lung Adenocarcinoma (TCGA-LUAD) project.
> NCI Genomic Data Commons. https://portal.gdc.cancer.gov/projects/TCGA-LUAD

## What the repository licence does and does not cover

`LICENSE` is the MIT licence, and it is kept as the bare MIT text so that
automated licence detection recognises it. Its scope, stated here rather than in
the licence file, is:

**Covered:** the analysis code in `scripts/` and the documentation in `docs/`.

**Not covered:** the underlying patient data. The MIT licence cannot and does not
grant rights over TCGA data. The files under `data/manifests/` and `results/` are
derived from the open-access tier of the NCI Genomic Data Commons and remain
subject to GDC data-use policy; reuse should follow the TCGA publication and
data-use guidelines and cite TCGA as above.

**Also not covered:** the archived third-party resources. The Enrichr gene-set
definitions under `results/genesets/` and the HM450 probe annotation remain
under the licences of their providers (Enrichr/MaayanLab and the Zhou
laboratory). STRING's network is not redistributed here; only its release
identifier and query parameters are recorded.

## Ethics

This study is a secondary analysis of publicly available, de-identified
open-access data and did not require institutional review board approval.
