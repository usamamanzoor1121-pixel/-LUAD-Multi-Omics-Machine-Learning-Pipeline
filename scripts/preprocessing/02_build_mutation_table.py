"""Assemble the cohort-level somatic variant table.

Parses every downloaded per-aliquot masked MAF file, concatenates them into one
variant table keyed by patient barcode, and summarises it two ways: the
distribution of variant classifications, and per-gene mutation frequency as the
percentage of patients carrying at least one non-synonymous variant in that
gene. The non-synonymous classes follow the standard maftools convention and are
listed explicitly in the code.

A first-pass mutational burden is also written, but only as a processed
intermediate: it sums variants across every aliquot a patient contributed, which
double-counts patients sequenced more than once. The burden reported in the paper
comes from scripts/mutation/11_tumour_mutational_burden.py, which aggregates
across aliquots explicitly.

Requires the mutation payloads fetched by scripts/data_acquisition/01.

Inputs   data/raw/mutations/
Outputs  data/processed/LUAD_mutations_combined.csv.gz
         data/processed/tmb_per_patient_all_aliquots.csv
         results/tables/LUAD_variant_classification.csv
         results/tables/LUAD_mutation_frequencies.csv
"""
from pathlib import Path
import gzip
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "mutations"
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results" / "tables"
PROCESSED.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

KEEP_COLS = ["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
             "Variant_Classification", "Variant_Type", "Reference_Allele",
             "Tumor_Seq_Allele2", "Tumor_Sample_Barcode"]

NON_SYNONYMOUS = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site",
    "Nonstop_Mutation",
}

# WES exonic target size used by TCGA MC3 / GDC analyses (~38 Mb), used only
# to express TMB in the conventional mutations/Mb unit.
WES_MB = 38.0

maf_files = list(RAW.glob("*/*.maf.gz"))
print(f"Found {len(maf_files)} MAF files on disk.")

frames = []
n_failed = 0
for fp in maf_files:
    try:
        df = pd.read_csv(fp, sep="\t", comment="#", low_memory=False, usecols=lambda c: c in KEEP_COLS)
        frames.append(df)
    except Exception as e:
        n_failed += 1

print(f"Parsed {len(frames)} files successfully, {n_failed} failed.")
maf = pd.concat(frames, ignore_index=True)
maf["patient"] = maf["Tumor_Sample_Barcode"].str.slice(0, 12)
print(f"Combined MAF: {maf.shape[0]} variants across {maf.patient.nunique()} unique patients.")

maf.to_csv(PROCESSED / "LUAD_mutations_combined.csv.gz", index=False, compression="gzip")

# ── Variant classification distribution ────────────────────────────────────
vc_dist = maf["Variant_Classification"].value_counts()
vc_dist_pct = (vc_dist / vc_dist.sum() * 100).round(2)
vc_df = pd.DataFrame({"count": vc_dist, "pct": vc_dist_pct})
vc_df.to_csv(RESULTS / "LUAD_variant_classification.csv")
print("\nVariant classification distribution:\n", vc_df)

# ── Gene-level mutation frequency (non-synonymous only) ───────────────────
n_patients = maf.patient.nunique()
nonsyn = maf[maf["Variant_Classification"].isin(NON_SYNONYMOUS)]
gene_patient = nonsyn.drop_duplicates(["Hugo_Symbol", "patient"])
gene_freq = gene_patient.groupby("Hugo_Symbol")["patient"].nunique().sort_values(ascending=False)
gene_freq_pct = (gene_freq / n_patients * 100).round(2)
freq_df = pd.DataFrame({"n_patients_mutated": gene_freq, "pct_patients": gene_freq_pct}).reset_index()
freq_df.columns = ["gene", "n_patients_mutated", "pct_patients"]
freq_df.to_csv(RESULTS / "LUAD_mutation_frequencies.csv", index=False)
print(f"\nTop 20 mutated genes (of {n_patients} patients):\n", freq_df.head(20).to_string(index=False))

# ── Tumor Mutational Burden per patient ────────────────────────────────────
tmb_counts = nonsyn.groupby("patient").size()
tmb = (tmb_counts / WES_MB).rename("TMB_per_Mb").to_frame()
tmb["n_variants"] = tmb_counts
cutoff90 = tmb["TMB_per_Mb"].quantile(0.90)
tmb["hypermutated"] = tmb["TMB_per_Mb"] > cutoff90
tmb.reset_index().to_csv(PROCESSED / "tmb_per_patient_all_aliquots.csv", index=False)
print(f"\nTMB summary: median={tmb['TMB_per_Mb'].median():.2f}/Mb, "
      f"90th pct cutoff={cutoff90:.2f}/Mb, n_hypermutated={tmb['hypermutated'].sum()}")

print("\nSTEP 3 COMPLETE — mutation analysis saved to data/results/")
