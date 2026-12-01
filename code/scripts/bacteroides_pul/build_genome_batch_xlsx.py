#!/usr/bin/env python3
"""
Build NCBI Genome Batch submission xlsx files for 10,360 MAGs.

Inputs (relative to project root):
  document/manuscript/ncbi/mags/attributes*.tsv   -- BioSample accessions from NCBI
  analyses/bacteroides_pul/mag_coverage.tsv        -- length-weighted k-mer coverage
  analyses/bacteroides_pul/isabl1_nc_mags.txt      -- ordered MAG list

Output:
  document/manuscript/ncbi/mags/genome_batch_part{NN}.xlsx  (400 MAGs each)

Columns filled:
  biosample_accession, sample_name, assembly_method, assembly_method_version,
  genome_coverage, sequencing_technology, filename
All other template columns are left empty.
"""

import csv
import glob
import openpyxl
from pathlib import Path

# --- Config ---
CHUNK_SIZE      = 400
ASSEMBLY_METHOD = "SPAdes"
ASSEMBLY_VER    = "4.1.0"
SEQ_TECH        = "Illumina"
NCBI_DIR        = Path("document/manuscript/ncbi/mags")
MAG_LIST        = Path("analyses/bacteroides_pul/isabl1_nc_mags.txt")
COVERAGE_TSV    = Path("analyses/bacteroides_pul/mag_coverage.tsv")

# Template column order (from the Genome_data sheet header)
COLUMNS = [
    "biosample_accession", "sample_name", "assembly_date", "assembly_name",
    "assembly_method", "assembly_method_version", "genome_coverage",
    "sequencing_technology", "reference_genome", "update_for",
    "bacteria_available_from", "filename",
]

# --- Load BioSample accessions ---
accession_map = {}   # sample_name -> biosample_accession
for tsv_path in sorted(NCBI_DIR.glob("attributes*.tsv")):
    with open(tsv_path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            accession_map[row["sample_name"]] = row["accession"]

print(f"Loaded {len(accession_map)} BioSample accessions")

# --- Load coverage ---
coverage_map = {}   # mag_id -> coverage string (e.g. "12.34x")
with open(COVERAGE_TSV, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        cov = row["coverage"]
        coverage_map[row["mag_id"]] = f"{cov}x" if cov != "NA" else "NA"

print(f"Loaded coverage for {len(coverage_map)} MAGs")

# --- Load ordered MAG list ---
mags = MAG_LIST.read_text().splitlines()
print(f"MAG list: {len(mags)} entries")

# Validate
missing_acc = [m for m in mags if m not in accession_map]
missing_cov = [m for m in mags if m not in coverage_map]
if missing_acc:
    print(f"WARNING: {len(missing_acc)} MAGs missing BioSample accession")
if missing_cov:
    print(f"WARNING: {len(missing_cov)} MAGs missing coverage")

# --- Build rows ---
rows = []
for mag in mags:
    rows.append({
        "biosample_accession":    accession_map.get(mag, ""),
        "sample_name":            mag,
        "assembly_date":          "",
        "assembly_name":          "",
        "assembly_method":        ASSEMBLY_METHOD,
        "assembly_method_version": ASSEMBLY_VER,
        "genome_coverage":        coverage_map.get(mag, ""),
        "sequencing_technology":  SEQ_TECH,
        "reference_genome":       "",
        "update_for":             "",
        "bacteria_available_from": "",
        "filename":               f"{mag}.fna",
    })

# --- Split and write xlsx ---
n_chunks = (len(rows) + CHUNK_SIZE - 1) // CHUNK_SIZE
print(f"Writing {n_chunks} xlsx files ({CHUNK_SIZE} MAGs each, last may be smaller)...")

for i in range(n_chunks):
    chunk = rows[i * CHUNK_SIZE : (i + 1) * CHUNK_SIZE]
    part_num = i + 1
    out_path = NCBI_DIR / f"genome_batch_part{part_num:02d}.xlsx"

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Genome_data"

    # Header row
    ws.append(COLUMNS)

    # Data rows
    for row in chunk:
        ws.append([row[col] for col in COLUMNS])

    wb.save(out_path)
    print(f"  {out_path.name}: {len(chunk)} MAGs")

print("Done.")
