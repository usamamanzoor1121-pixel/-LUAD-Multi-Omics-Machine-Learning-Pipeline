"""Tumour mutational burden, aggregated across sequencing aliquots.

A patient may contribute more than one tumour sample barcode to the GDC masked
MAF files. Where those barcodes share the primary-tumour sample-type code and
their variant-call sets overlap, they represent replicate sequencing of a single
specimen, so summing variant counts across them counts the same mutation more
than once and inflates burden for exactly those patients.

Burden is therefore computed by restricting to primary-tumour barcodes and then
taking the union of unique variant calls -- keyed on chromosome, position,
reference allele and alternate allele -- across a patient's aliquots. Burden is
expressed per 38 Mb, the conventional whole-exome footprint; values obtained
this way are not directly comparable with the targeted panels used clinically.
The hypermutator threshold is defined empirically as the 90th percentile of the
cohort distribution rather than taken from a panel-derived cut-point.

Because the choice of aggregation rule is a judgement call, all three candidate
policies are computed side by side and written out together, so its effect on
the burden distribution and on hypermutator calls is visible in the output:

  ALL_ALIQUOTS   sum over every barcode, no filtering or de-duplication
  ONE_ALIQUOT    a single deterministic representative barcode per patient
  UNION          primary-tumour barcodes, union of unique variant calls  <-- used

Downstream consumers read the TMB_per_Mb_UNION column.

Inputs   data/processed/LUAD_mutations_combined.csv.gz
Outputs  results/tables/LUAD_TMB.csv
         results/tables/tmb_multi_barcode_diagnostics.csv
         results/tables/tmb_multi_barcode_policy_comparison.csv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results" / "tables"
RESULTS.mkdir(parents=True, exist_ok=True)

NON_SYNONYMOUS = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site",
    "Nonstop_Mutation",
}
WES_MB = 38.0

maf = pd.read_csv(PROCESSED / "LUAD_mutations_combined.csv.gz")
maf["patient"] = maf["Tumor_Sample_Barcode"].str.slice(0, 12)
maf["sample_type_code"] = maf["Tumor_Sample_Barcode"].str.slice(13, 15)
maf["variant_key"] = (maf["Chromosome"].astype(str) + ":" + maf["Start_Position"].astype(str)
                       + ":" + maf["Reference_Allele"].astype(str) + ":" + maf["Tumor_Seq_Allele2"].astype(str))

# ── Diagnostics: multi-barcode patients ────────────────────────────────────
per_patient_barcodes = maf.groupby("patient")["Tumor_Sample_Barcode"].unique()
diag_rows = []
for pat, barcodes in per_patient_barcodes.items():
    codes = sorted(set(b[13:15] for b in barcodes))
    diag_rows.append({
        "patient": pat, "n_barcodes": len(barcodes),
        "sample_type_codes": ",".join(codes),
        "multi_barcode": len(barcodes) > 1,
        "mixed_sample_type": len(codes) > 1,
        "barcodes": ";".join(sorted(barcodes)),
    })
diag_df = pd.DataFrame(diag_rows)
diag_df.to_csv(RESULTS / "tmb_multi_barcode_diagnostics.csv", index=False)
print(f"Patients total: {len(diag_df)}")
print(f"Multi-barcode patients: {diag_df.multi_barcode.sum()}")
print(f"Patients with mixed sample types (Primary + Recurrent): {diag_df.mixed_sample_type.sum()}")

nonsyn_all = maf[maf["Variant_Classification"].isin(NON_SYNONYMOUS)]

# ── Policy A: ALL_ALIQUOTS — sum variant calls over every barcode a patient
#    contributed, with no sample-type filter and no de-duplication.
tmb_all_aliquots = nonsyn_all.groupby("patient").size().rename("n_variants_ALL_ALIQUOTS")

# ── Policy B: ONE_ALIQUOT — a single, arbitrarily chosen representative
#    barcode per patient (lowest barcode, so the choice is deterministic).
first_barcode = maf.groupby("patient")["Tumor_Sample_Barcode"].min()
nonsyn_first = nonsyn_all[nonsyn_all.apply(lambda r: r["Tumor_Sample_Barcode"] == first_barcode[r["patient"]], axis=1)]
tmb_one_aliquot = nonsyn_first.groupby("patient").size().rename("n_variants_ONE_ALIQUOT")

# ── Policy C: UNION (the policy used in the paper) — primary tumour barcodes
#    only, then the union of unique variant keys across a patient's replicate
#    primary-tumour aliquots, so a call seen in several aliquots counts once.
nonsyn_primary = nonsyn_all[nonsyn_all.sample_type_code == "01"]
n_patients_before = nonsyn_all.patient.nunique()
n_patients_after = nonsyn_primary.patient.nunique()
print(f"\nPatients with >=1 non-synonymous variant: before Primary-Tumor filter={n_patients_before}, "
      f"after={n_patients_after} (expect no loss, verified separately that every patient has a '01' barcode)")

unique_variants_per_patient = nonsyn_primary.drop_duplicates(["patient", "variant_key"])
tmb_union = unique_variants_per_patient.groupby("patient").size().rename("n_variants_UNION")

# ── Combine, compute TMB/Mb, classify hypermutators per policy ─────────────
tmb = pd.concat([tmb_all_aliquots, tmb_one_aliquot, tmb_union], axis=1).fillna(0).astype(int)
tmb = tmb.reset_index()
for policy in ["ALL_ALIQUOTS", "ONE_ALIQUOT", "UNION"]:
    tmb[f"TMB_per_Mb_{policy}"] = tmb[f"n_variants_{policy}"] / WES_MB
    cutoff = tmb[f"TMB_per_Mb_{policy}"].quantile(0.90)
    tmb[f"hypermutated_{policy}"] = tmb[f"TMB_per_Mb_{policy}"] > cutoff
    print(f"\n[{policy}] median TMB={tmb[f'TMB_per_Mb_{policy}'].median():.2f}/Mb, "
          f"90th pct cutoff={cutoff:.2f}/Mb, n_hypermutated={tmb[f'hypermutated_{policy}'].sum()}")

tmb = tmb.merge(diag_df[["patient", "n_barcodes", "multi_barcode", "mixed_sample_type"]], on="patient", how="left")
tmb.to_csv(RESULTS / "LUAD_TMB.csv", index=False)

# ── How much does the aggregation policy matter per multi-aliquot patient? ──
multi = tmb[tmb.multi_barcode]
multi_compare = multi[["patient", "n_barcodes", "n_variants_ALL_ALIQUOTS", "n_variants_UNION",
                        "TMB_per_Mb_ALL_ALIQUOTS", "TMB_per_Mb_UNION",
                        "hypermutated_ALL_ALIQUOTS", "hypermutated_UNION"]].copy()
multi_compare["pct_reduction"] = (1 - multi_compare.n_variants_UNION / multi_compare.n_variants_ALL_ALIQUOTS) * 100
multi_compare.to_csv(RESULTS / "tmb_multi_barcode_policy_comparison.csv", index=False)
print(f"\n--- Multi-aliquot patients: ALL_ALIQUOTS vs UNION ---")
print(multi_compare.sort_values("pct_reduction", ascending=False).to_string(index=False))

changed_hyper = tmb[tmb.hypermutated_ALL_ALIQUOTS != tmb.hypermutated_UNION]
print(f"\nPatients whose hypermutator call differs between ALL_ALIQUOTS and UNION: {len(changed_hyper)}")
if len(changed_hyper):
    print(changed_hyper[["patient", "TMB_per_Mb_ALL_ALIQUOTS", "TMB_per_Mb_UNION",
                          "hypermutated_ALL_ALIQUOTS", "hypermutated_UNION"]].to_string(index=False))

print("\ndone")
