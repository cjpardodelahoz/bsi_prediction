#!/usr/bin/env python3
"""
Parse GT-Pro output for E. faecium (species 102320 = Enterococcus_B faecium_A
in GT-Pro's 20190723 GTDB-based taxonomy), build per-patient merged GT-Pro
metagenotype files, and write per-patient sample lists for StrainFacts fitting.

Output format for merged GT-Pro files (no header, TSV):
  sample_id  species_id  global_pos  contig  local_pos  ref  alt  ref_count  alt_count

This matches the `sfacts load --gtpro-metagenotype` format exactly.

Usage (run after GT-Pro genotyping completes):
    python parse_gtpro.py

Inputs:
    analyses/molecular_strain_dynamics/gtpro/raw/<sample>.tsv.gz
    analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv
    /data1/xavierj/carlos/dbs/gtpro/variants_main.covered.hq.snp_dict.tsv

Outputs:
    analyses/molecular_strain_dynamics/gtpro/parsed/<sample>.efm.tsv  -- per-sample E. faecium cache
    analyses/molecular_strain_dynamics/gtpro/merged/<patient>.merged.tsv  -- per-patient merged GT-Pro
    analyses/molecular_strain_dynamics/strainfacts/patients_for_sfacts.tsv
"""

import os
import sys
import glob
import gzip
import pandas as pd
import numpy as np
from collections import Counter, defaultdict

PROJ      = "/data1/xavierj/carlos/bsi_prediction"
SNP_DICT  = "/data1/xavierj/carlos/dbs/gtpro/variants_main.covered.hq.snp_dict.tsv"
RAW_DIR   = f"{PROJ}/analyses/molecular_strain_dynamics/gtpro/raw"
PARSED_DIR= f"{PROJ}/analyses/molecular_strain_dynamics/gtpro/parsed"
MERGED_DIR= f"{PROJ}/analyses/molecular_strain_dynamics/gtpro/merged"
SFACTS_DIR= f"{PROJ}/analyses/molecular_strain_dynamics/strainfacts"
SAMPLES_TSV = f"{PROJ}/analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv"

# E. faecium species ID in GT-Pro DB (20190723 GTDB taxonomy = Enterococcus_B faecium_A)
# NOTE: species 102353 (Enterococcus_B faecium) has 0 SNPs in this DB;
#       species 102320 has 36 SNP positions.
EFAECIUM_SPECIES = "102320"

# Minimum number of samples per patient for StrainFacts (need ≥2 for deconvolution)
MIN_SAMPLES_SFACTS = 2
# Minimum number of SNP positions covered in ≥2 samples per patient
# NOTE: GT-Pro DB 20190723 has only 36 E. faecium positions total; set low threshold
MIN_POSITIONS = 5

for d in [PARSED_DIR, MERGED_DIR, SFACTS_DIR, f"{SFACTS_DIR}/fits", f"{SFACTS_DIR}/results"]:
    os.makedirs(d, exist_ok=True)


def load_snp_dict_efm():
    """
    Load SNP dictionary entries for E. faecium (species 102320).
    Returns: dict of {global_pos_int: (contig, local_pos_str, ref, alt)}
    """
    d = {}
    with open(SNP_DICT) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if parts[0] != EFAECIUM_SPECIES:
                continue
            pos = int(parts[1])
            contig = parts[2]
            local_pos = parts[3]
            ref = parts[4]
            alt = parts[5]
            d[pos] = (contig, local_pos, ref, alt)
    print(f"Loaded {len(d)} SNP positions for E. faecium (species {EFAECIUM_SPECIES})")
    return d


def parse_gtpro_sample(sample_id, snp_dict_efm):
    """
    Parse GT-Pro raw .tsv.gz for one sample, filter to E. faecium (102320),
    and return a list of 8-col lines (no sample_id prefix).
    Reads the gzip file natively (GT_Pro parse doesn't support .tsv.gz).
    Uses a per-sample cache file to avoid re-running.

    kmer_id encoding: sp(6 chars) + allele(1 char: 0=ref, 1=alt) + pos(rest)
    Output cols: species_id, global_pos, contig, local_pos, ref, alt, ref_count, alt_count
    """
    raw_file = f"{RAW_DIR}/{sample_id}.tsv.gz"
    cache_file = f"{PARSED_DIR}/{sample_id}.efm.tsv"

    if not os.path.exists(raw_file):
        print(f"  WARNING: missing raw file for {sample_id}")
        return []

    # Use cache if available
    if os.path.exists(cache_file):
        with open(cache_file) as f:
            lines = [l.rstrip("\n") for l in f if l.strip()]
        print(f"  {sample_id}: {len(lines)} E. faecium SNPs (cached)")
        return lines

    # Read gzip file and aggregate kmer counts per position per allele
    pos_counts = defaultdict(lambda: [0, 0])  # {pos_int: [ref_count, alt_count]}
    try:
        with gzip.open(raw_file, 'rt') as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) < 2:
                    continue
                kmer_id = parts[0]
                if len(kmer_id) < 8:
                    continue
                if kmer_id[0:6] != EFAECIUM_SPECIES:
                    continue
                allele = int(kmer_id[6])
                pos = int(kmer_id[7:])
                count = int(parts[1])
                if allele == 0:
                    pos_counts[pos][0] += count
                elif allele == 1:
                    pos_counts[pos][1] += count
    except Exception as e:
        print(f"  WARNING: Error reading {raw_file}: {e}")
        return []

    # Join with SNP dict — only emit positions that are in the dict
    efm_lines = []
    for pos, (contig, local_pos, ref, alt) in snp_dict_efm.items():
        ref_count, alt_count = pos_counts.get(pos, [0, 0])
        if ref_count + alt_count > 0:
            efm_lines.append(f"{EFAECIUM_SPECIES}\t{pos}\t{contig}\t{local_pos}\t{ref}\t{alt}\t{ref_count}\t{alt_count}")

    # Write cache
    with open(cache_file, "w") as f:
        f.write("\n".join(efm_lines) + ("\n" if efm_lines else ""))

    print(f"  {sample_id}: {len(efm_lines)} E. faecium SNP positions covered")
    return efm_lines


def build_patient_merged(patient_id, sample_list, snp_dict_efm):
    """
    Build merged GT-Pro metagenotype file for a patient.
    Format: sample_id TAB <8-col GT_Pro parse output> (no header).
    Filters to SNP positions present in ≥2 samples with ≥MIN_POSITIONS total.
    """
    merged_file = f"{MERGED_DIR}/{patient_id}.merged.tsv"

    print(f"Patient {patient_id}: {len(sample_list)} samples")

    # Collect E. faecium lines per sample
    per_sample_lines = {}
    for sample_id in sample_list:
        lines = parse_gtpro_sample(sample_id, snp_dict_efm)
        if lines:
            per_sample_lines[sample_id] = lines

    if len(per_sample_lines) < MIN_SAMPLES_SFACTS:
        print(f"  -> Only {len(per_sample_lines)} samples with data, skipping")
        return None

    # Find positions (col 1 = global_pos) present in ≥2 samples
    pos_counter = Counter()
    for lines in per_sample_lines.values():
        sample_positions = set(line.split("\t")[1] for line in lines)
        pos_counter.update(sample_positions)
    good_positions = {pos for pos, cnt in pos_counter.items() if cnt >= 2}

    print(f"  Positions in ≥2 samples: {len(good_positions)}")
    if len(good_positions) < MIN_POSITIONS:
        print(f"  -> Too few informative positions (<{MIN_POSITIONS}), skipping")
        return None

    # Write merged file: sample_id prepended to each filtered line
    sample_order = sorted(per_sample_lines.keys())
    with open(merged_file, "w") as fout:
        for sample_id in sample_order:
            for line in per_sample_lines[sample_id]:
                global_pos = line.split("\t")[1]
                if global_pos in good_positions:
                    fout.write(f"{sample_id}\t{line}\n")

    n_pos = len(good_positions)
    print(f"  -> Saved merged file ({len(sample_order)} samples, {n_pos} positions): {merged_file}")

    return {
        "patient_id":   patient_id,
        "n_samples":    len(sample_order),
        "n_positions":  n_pos,
        "merged_file":  merged_file,
        "samples":      ",".join(sample_order)
    }


def main():
    # Load SNP dict for E. faecium at startup (shared across all sample parses)
    snp_dict_efm = load_snp_dict_efm()

    # Load sample manifest
    samples_meta = pd.read_csv(SAMPLES_TSV, sep="\t")
    print(f"Total samples in manifest: {len(samples_meta)}")
    print(f"Total patients: {samples_meta['PatientID'].nunique()}")

    # Check how many GT-Pro outputs exist
    raw_files = glob.glob(f"{RAW_DIR}/*.tsv.gz")
    print(f"GT-Pro raw output files found: {len(raw_files)}")

    if len(raw_files) == 0:
        print("ERROR: No GT-Pro output files found. Run run_gtpro_array.sh first.")
        sys.exit(1)

    # Map filenames to sample IDs
    available_samples = set(
        os.path.basename(f).replace(".tsv.gz", "") for f in raw_files
    )
    samples_meta["has_gtpro"] = samples_meta["Sample"].isin(available_samples)
    print(f"Samples with GT-Pro output: {samples_meta['has_gtpro'].sum()}")

    # Process patients with ≥MIN_SAMPLES_SFACTS samples having GT-Pro output
    patient_counts = (samples_meta[samples_meta["has_gtpro"]]
                      .groupby("PatientID")["Sample"].nunique())
    target_patients = patient_counts[patient_counts >= MIN_SAMPLES_SFACTS].index.tolist()
    print(f"Patients with ≥{MIN_SAMPLES_SFACTS} metagenome samples: {len(target_patients)}")

    # Build per-patient merged GT-Pro files
    patient_records = []
    for patient_id in sorted(target_patients):
        sample_list = (samples_meta[
            (samples_meta["PatientID"] == patient_id) &
            (samples_meta["has_gtpro"])
        ].sort_values("DayRelativeToNearestHCT")["Sample"].tolist())

        record = build_patient_merged(patient_id, sample_list, snp_dict_efm)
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
