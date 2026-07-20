#!/usr/bin/env python3
"""
Parse GT-Pro output for E. faecium (species 102492), build per-patient
metagenotype matrices in StrainFacts NetCDF format, and write per-patient
sample lists for StrainFacts fitting.

Usage (run after GT-Pro genotyping completes):
    python parse_gtpro.py

Inputs:
    analyses/molecular_strain_dynamics/gtpro/raw/     -- GT-Pro raw .tsv.lz4 files
    analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv
    /data1/xavierj/carlos/dbs/gtpro/variants_main.covered.hq.snp_dict.tsv

Outputs:
    analyses/molecular_strain_dynamics/gtpro/parsed/<sample>.tsv    -- per-sample parsed
    analyses/molecular_strain_dynamics/gtpro/mgen/<patient>.mgen.tsv -- per-patient metagenotype TSV
    analyses/molecular_strain_dynamics/strainfacts/patients_for_sfacts.tsv
"""

import os
import sys
import subprocess
import glob
import pandas as pd
import numpy as np

PROJ     = "/data1/xavierj/carlos/bsi_prediction"
GTPRO    = "/data1/xavierj/carlos/software/gt-pro/GT_Pro"
DB       = "/data1/xavierj/carlos/dbs/gtpro/20190723_881species"
SNP_DICT = "/data1/xavierj/carlos/dbs/gtpro/variants_main.covered.hq.snp_dict.tsv"
RAW_DIR  = f"{PROJ}/analyses/molecular_strain_dynamics/gtpro/raw"
PARSED_DIR = f"{PROJ}/analyses/molecular_strain_dynamics/gtpro/parsed"
MGEN_DIR = f"{PROJ}/analyses/molecular_strain_dynamics/gtpro/mgen"
SFACTS_DIR = f"{PROJ}/analyses/molecular_strain_dynamics/strainfacts"
SAMPLES_TSV = f"{PROJ}/analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv"

# E. faecium species ID in UHGG v1.0
EFAECIUM_SPECIES = "102492"

# SNP filter: minimum total coverage per position across all samples
MIN_TOTAL_COVERAGE = 3
# Minimum number of samples per patient for StrainFacts (need ≥2 for deconvolution)
MIN_SAMPLES_SFACTS = 2

for d in [PARSED_DIR, MGEN_DIR, SFACTS_DIR]:
    os.makedirs(d, exist_ok=True)


def parse_gtpro_sample(sample_id):
    """Parse GT-Pro raw output for one sample, return E. faecium SNPs only."""
    raw_file = f"{RAW_DIR}/{sample_id}.tsv.lz4"
    parsed_file = f"{PARSED_DIR}/{sample_id}.efm.tsv"

    if not os.path.exists(raw_file):
        print(f"  WARNING: missing raw file for {sample_id}")
        return None

    if os.path.exists(parsed_file):
        print(f"  {sample_id}: already parsed, loading cached")
        df = pd.read_csv(parsed_file, sep="\t",
                         names=["species","global_pos","contig","local_pos",
                                "allele1","allele2","cnt1","cnt2"])
        return df

    # Run GT_Pro parse (decompresses lz4 and formats output)
    cmd = [GTPRO, "parse", "--dict", SNP_DICT, "--in", raw_file]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)

    lines = []
    for line in result.stdout.strip().split("\n"):
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 8:
            continue
        if parts[0] != EFAECIUM_SPECIES:
            continue
        lines.append(parts[:8])

    if not lines:
        print(f"  {sample_id}: no E. faecium SNPs detected")
        return None

    df = pd.DataFrame(lines, columns=["species","global_pos","contig","local_pos",
                                       "allele1","allele2","cnt1","cnt2"])
    df["cnt1"] = pd.to_numeric(df["cnt1"])
    df["cnt2"] = pd.to_numeric(df["cnt2"])
    df["total"] = df["cnt1"] + df["cnt2"]

    # Write cache
    df.to_csv(parsed_file, sep="\t", index=False, header=False)
    print(f"  {sample_id}: {len(df)} E. faecium SNPs, median coverage {df['total'].median():.1f}")
    return df


def build_patient_mgen(patient_id, sample_list, samples_meta):
    """Build metagenotype matrix for a patient and save as StrainFacts TSV."""
    mgen_file = f"{MGEN_DIR}/{patient_id}.mgen.tsv"

    print(f"Patient {patient_id}: {len(sample_list)} samples")

    per_sample = {}
    for sample_id in sample_list:
        df = parse_gtpro_sample(sample_id)
        if df is not None and len(df) > 0:
            per_sample[sample_id] = df

    if len(per_sample) < MIN_SAMPLES_SFACTS:
        print(f"  -> Only {len(per_sample)} samples with data, skipping")
        return None

    # Get SNP positions present in ≥2 samples
    all_positions = pd.concat(
        [df[["global_pos","contig"]].assign(sample=s) for s, df in per_sample.items()]
    )
    pos_counts = all_positions.groupby("global_pos")["sample"].nunique()
    good_positions = set(pos_counts[pos_counts >= 2].index)
    print(f"  Positions in ≥2 samples: {len(good_positions)}")

    if len(good_positions) < 100:
        print(f"  -> Too few informative positions (<100), skipping")
        return None

    # Build metagenotype matrix: sample × position, counts (cnt1, cnt2)
    # StrainFacts TSV format: sample_id, position_id, ref_allele_count, alt_allele_count
    rows = []
    pos_list = sorted(good_positions)
    pos_idx = {p: i for i, p in enumerate(pos_list)}

    for sample_id, df in per_sample.items():
        df_filt = df[df["global_pos"].isin(good_positions)].copy()
        for _, row in df_filt.iterrows():
            pos_i = pos_idx[row["global_pos"]]
            rows.append({
                "sample_id": sample_id,
                "position":  pos_i,
                "ref_count": int(row["cnt1"]),
                "alt_count": int(row["cnt2"])
            })

    mgen_df = pd.DataFrame(rows)
    mgen_df.to_csv(mgen_file, sep="\t", index=False)
    print(f"  -> Saved {mgen_file} ({len(per_sample)} samples, {len(pos_list)} positions)")
    return {
        "patient_id": patient_id,
        "n_samples": len(per_sample),
        "n_positions": len(pos_list),
        "mgen_file": mgen_file,
        "samples": ",".join(per_sample.keys())
    }


def main():
    # Load sample manifest
    samples_meta = pd.read_csv(SAMPLES_TSV, sep="\t")
    print(f"Total samples in manifest: {len(samples_meta)}")
    print(f"Total patients: {samples_meta['PatientID'].nunique()}")

    # Check how many GT-Pro outputs exist
    raw_files = glob.glob(f"{RAW_DIR}/*.tsv.lz4")
    print(f"GT-Pro raw output files found: {len(raw_files)}")

    if len(raw_files) == 0:
        print("ERROR: No GT-Pro output files found. Run run_gtpro_array.sh first.")
        sys.exit(1)

    # Map filenames to sample IDs
    available_samples = set(
        os.path.basename(f).replace(".tsv.lz4", "") for f in raw_files
    )
    samples_meta["has_gtpro"] = samples_meta["Sample"].isin(available_samples)
    print(f"Samples with GT-Pro output: {samples_meta['has_gtpro'].sum()}")

    # Process patients with ≥MIN_SAMPLES_SFACTS samples having GT-Pro output
    patient_counts = samples_meta[samples_meta["has_gtpro"]].groupby("PatientID")["Sample"].nunique()
    target_patients = patient_counts[patient_counts >= MIN_SAMPLES_SFACTS].index.tolist()
    print(f"Patients with ≥{MIN_SAMPLES_SFACTS} metagenome samples: {len(target_patients)}")

    # Build per-patient metagenotype matrices
    patient_records = []
    for patient_id in sorted(target_patients):
        sample_list = samples_meta[
            (samples_meta["PatientID"] == patient_id) &
            (samples_meta["has_gtpro"])
        ].sort_values("DayRelativeToNearestHCT")["Sample"].tolist()

        record = build_patient_mgen(patient_id, sample_list, samples_meta)
        if record is not None:
            patient_records.append(record)

    if not patient_records:
        print("ERROR: No patients with sufficient data for StrainFacts.")
        sys.exit(1)

    # Save summary of patients for StrainFacts
    sfacts_patients = pd.DataFrame(patient_records)
    out_file = f"{SFACTS_DIR}/patients_for_sfacts.tsv"
    sfacts_patients.to_csv(out_file, sep="\t", index=False)
    print(f"\nSaved {len(patient_records)} patients to {out_file}")
    print(sfacts_patients[["patient_id","n_samples","n_positions"]].to_string(index=False))


if __name__ == "__main__":
    main()
