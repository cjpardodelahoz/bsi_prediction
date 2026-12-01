#!/usr/bin/env python3
"""
Create NCBI genome batch submission directory structure on HPC.

For each batch (400 MAGs, last batch may be smaller):
  document/manuscript/ncbi/mags/batches/batch_NN/
    genome_batch_partNN.xlsx   (xlsx metadata file)
    fasta/
      {mag_id}.fna             (hardlinks to analyses/bacteroides_pul/mags/)

Runs on HPC with CWD = /data1/xavierj/carlos/bsi_prediction
"""

import os
import sys
from pathlib import Path

CHUNK_SIZE   = 400
PROJECT_ROOT = Path("/data1/xavierj/carlos/bsi_prediction")
MAG_LIST     = PROJECT_ROOT / "analyses/bacteroides_pul/isabl1_nc_mags.txt"
FASTA_DIR    = PROJECT_ROOT / "analyses/bacteroides_pul/mags"
NCBI_DIR     = PROJECT_ROOT / "document/manuscript/ncbi/mags"
BATCHES_DIR  = NCBI_DIR / "batches"

# Load ordered MAG list
mags = MAG_LIST.read_text().splitlines()
print(f"MAG list: {len(mags)} entries")

# Validate FASTA source dir
if not FASTA_DIR.exists():
    sys.exit(f"ERROR: FASTA dir not found: {FASTA_DIR}")

BATCHES_DIR.mkdir(parents=True, exist_ok=True)

n_chunks = (len(mags) + CHUNK_SIZE - 1) // CHUNK_SIZE
print(f"Creating {n_chunks} batch directories in {BATCHES_DIR}")

missing_fasta = []

for i in range(n_chunks):
    chunk     = mags[i * CHUNK_SIZE : (i + 1) * CHUNK_SIZE]
    part_num  = i + 1
    batch_dir = BATCHES_DIR / f"batch_{part_num:02d}"
    fasta_sub = batch_dir / "fasta"
    fasta_sub.mkdir(parents=True, exist_ok=True)

    # Hardlink the xlsx file
    src_xlsx = NCBI_DIR / f"genome_batch_part{part_num:02d}.xlsx"
    dst_xlsx = batch_dir / src_xlsx.name
    if src_xlsx.exists() and not dst_xlsx.exists():
        os.link(src_xlsx, dst_xlsx)

    # Hardlink each FASTA file
    n_ok = 0
    for mag in chunk:
        src = FASTA_DIR / f"{mag}.fna"
        dst = fasta_sub / f"{mag}.fna"
        if dst.exists():
            n_ok += 1
            continue
        if src.exists():
            os.link(src, dst)
            n_ok += 1
        else:
            missing_fasta.append(mag)

    print(f"  batch_{part_num:02d}: {n_ok}/{len(chunk)} FASTAs linked, xlsx={'OK' if dst_xlsx.exists() else 'MISSING'}")

if missing_fasta:
    print(f"\nWARNING: {len(missing_fasta)} FASTA files not found:")
    for m in missing_fasta[:20]:
        print(f"  {m}.fna")
    if len(missing_fasta) > 20:
        print(f"  ... and {len(missing_fasta) - 20} more")
else:
    print("\nAll FASTA files linked successfully.")

print("Done.")
