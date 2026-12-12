# Reproducibility

This document says exactly what can be reproduced from this repository, how to
check it, what is fixed to a particular release, and where the genuine limits
are. It is deliberately specific about what is *not* guaranteed.

---

## The quickest check: do the tables still match the paper?

```bash
python3 scripts/validation/19_validate_results.py
```

This recomputes all **68 quantities the paper reports** from the committed
tables in `results/` and compares each against the published value. It needs
nothing but a clone and the Python dependencies — no data download, no pipeline
run — because the tables it reads are committed.

It exits 0 if every value matches and 1 otherwise, naming each quantity that
moved, the table it came from, the value the paper reports and the value
computed. On the published tables it reports 68/68.

Integers must match exactly. Rounded values must match at the precision the
paper states them to.

Run it again after any re-run of the pipeline. If a number has moved, this tells
you which one and by how much, which is far more useful than a pass/fail on the
whole analysis.

**What it is not.** It is a consistency check on the deposited results, not a
unit-test suite. This repository contains **no per-function tests** for the
analysis scripts, and `19_validate_results.py` does not exercise the analysis
code in isolation — it reads the committed outputs. A bug in a script that was
present when the published tables were produced would not be caught by it.

## Full reproduction

`docs/workflow.md` gives the dependency graph and the command for each of the 20
steps in order. In summary:

1. `environment/requirements.txt` pins every Python dependency to the version
   used. Python 3.10.12 was used.
2. `scripts/data_acquisition/01_download_cohort.py` fetches the payloads the
   committed manifests name, verifying each against its manifest MD5.
3. Steps 02 through 18 run the analysis and regenerate every table and figure.
4. `scripts/validation/19_validate_results.py` confirms the re-run reproduces
   the published numbers.

`results/logs/` holds the log of every step **as it was actually run** for the
published results, so a re-run can be compared against it line by line rather
than only at the level of final numbers.

## What is pinned, and why

An analysis that queries a live service is not reproducible: the same request
returns different data later. Three dependencies were pinned for this reason.

| Dependency | How it is pinned |
|---|---|
| The cohort | File manifests with MD5 checksums committed under `data/manifests/`. The cohort cannot drift when the GDC revises the project. |
| STRING | Queried at the version-stable address for release 12.5 rather than the unversioned endpoint. Release, score threshold and species recorded in `results/tables/string_version_used.txt`. |
| Gene-set definitions | KEGG and GO GMT files downloaded once and committed verbatim under `results/genesets/`, with SHA-256 checksum, byte count, term count and retrieval timestamp in `genesets_provenance.csv`. Every enrichment step reads the archived copy, never the live endpoint. |

Deleting an archived `.gmt` forces a fresh download, which will change its
checksum and, legitimately, the enrichment results. That is a real change in
the analysis, not a reproducibility failure — but it is a change, and the
provenance file is what makes it visible.

Re-running `00_build_manifests.py` likewise re-queries the GDC and may select a
different set of files from the one the paper analysed.

## Determinism

**Deterministic given the same inputs:** the count and beta matrices, the
differential-expression results, mutation frequency and the selection test,
differential methylation, the methylation–expression correlations, the survival
models, the figures and the summary tables. Re-running these on the same
`data/raw/` reproduces the committed tables.

**Seeded:** the permutation control in the integration step uses a fixed seed,
so the permuted median correlation (+0.003) is reproducible rather than merely
close.

**Not guaranteed bit-identical across environments:** floating-point summaries
can differ in their last digits across BLAS implementations, CPU architectures
and library versions. This is why `19_validate_results.py` compares at the
precision the paper reports rather than demanding bitwise equality, and why the
dependency versions are pinned.

## Known limits

- **No per-script unit tests.** Stated plainly because it matters: the
  validation step checks outputs against published values, not the correctness
  of intermediate functions.
- **R is a separate dependency.** `05_differential_expression_R.R` needs R 4.1.2
  with Bioconductor DESeq2 1.34.0. Without it, that step and
  `06_compare_implementations.py` cannot run. Nothing else is affected: the
  study's primary differential-expression result comes from pydeseq2, and the R
  run exists to show the two implementations agree.
- **Cross-implementation agreement is measured, not assumed.** pydeseq2
  documents that it yields similar but not identical results to R DESeq2.
  `results/tables/pydeseq2_vs_Rdeseq2_summary.csv` reports the agreement
  actually observed on these data; the disagreements are concentrated in
  very-low-count genes with extreme, imprecise fold changes and affect no
  significance call.
- **The GDC is a live archive.** The committed manifests fix what was analysed,
  but a file withdrawn from the GDC after publication could not be re-downloaded.
  The manifests and checksums make such a change detectable.
- **Download volume.** Roughly 8.7 GB of payloads, 6.3 GB of it methylation.
  Allow about 10 GB of free disk including the derived matrices.
- **Memory.** The heaviest step is the methylation analysis. It processes probes
  in blocks of 40,000 to stay inside roughly 2.3 GB; the analysis was developed
  within a 9 GB budget.
- **Bulk tissue is a correlational setting.** The cell-lineage attribution in
  step 07 establishes that a signal co-varies with one lineage more than
  another. It cannot establish cellular composition, and the paper does not
  claim it does.

## Repository history

Commits before the one that introduced the present contents belong to an
unrelated, simulated pipeline. Its outputs were never part of this study and its
README described methods this analysis does not use. Those files were removed in
that commit.

**The history has deliberately not been rewritten.** Nothing under `scripts/`,
`data/`, `results/`, `docs/` or `environment/` derives from that earlier
material, and `19_validate_results.py` lets you confirm that the current tables
are the ones the paper reports.
