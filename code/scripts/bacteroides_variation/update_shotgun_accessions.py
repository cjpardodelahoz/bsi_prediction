#!/usr/bin/env python3
"""
Step 1: Update Shotgun_PRJNA1464738 column with new accessions from processed-ok TSV.
Step 2: Add accession_to_report_metabiosis column:
        - Shotgun_PRJNA1464738 if available (direct Isabl upload = exact match)
        - else Accession for metabiosis (best size-match from other bioprojects)
"""

import csv

NCBI_DIR = "document/manuscript/ncbi"
TSV = f"{NCBI_DIR}/metadata-16233054-processed-ok.tsv"
CSV_PATH = f"{NCBI_DIR}/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv"

# --- Step 1: Build library_ID -> accession mapping from TSV ---
accession_map = {}
with open(TSV) as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        accession_map[row['library_ID']] = row['accession']

print("Accessions to add from processed-ok TSV:")
for k, v in sorted(accession_map.items()):
    print(f"  {k} -> {v}")

# --- Step 2: Read CSV, update PRJNA1464738 column, add new column ---
rows = []
updated_prjna = []
with open(CSV_PATH, newline='') as f:
    reader = csv.DictReader(f)
    fieldnames = list(reader.fieldnames)
    # Add new column after Percent difference if not already present
    if 'accession_to_report_metabiosis' not in fieldnames:
        fieldnames.append('accession_to_report_metabiosis')
    for row in reader:
        sample_id = row['SampleID']
        # Update PRJNA1464738 if in map
        if sample_id in accession_map:
            old_val = row['Shotgun_PRJNA1464738']
            row['Shotgun_PRJNA1464738'] = accession_map[sample_id]
            updated_prjna.append((sample_id, old_val, accession_map[sample_id]))
        # Set new column
        prjna = row['Shotgun_PRJNA1464738']
        fallback = row['Accession for metabiosis']
        row['accession_to_report_metabiosis'] = prjna if prjna != 'NA' else fallback
        rows.append(row)

print(f"\nRows updated in Shotgun_PRJNA1464738: {len(updated_prjna)}")
for s, old, new in sorted(updated_prjna):
    print(f"  {s}: {old} -> {new}")

# Count new column sources
n_prjna = sum(1 for r in rows if r['Shotgun_PRJNA1464738'] != 'NA')
n_fallback = sum(1 for r in rows if r['Shotgun_PRJNA1464738'] == 'NA')
print(f"\naccession_to_report_metabiosis sources:")
print(f"  From PRJNA1464738 (direct Isabl upload): {n_prjna}")
print(f"  From Accession for metabiosis (best size-match): {n_fallback}")

# Write back
with open(CSV_PATH, 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)

print("\nDone.")
