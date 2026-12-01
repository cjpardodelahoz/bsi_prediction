#!/usr/bin/env python3
"""
Refilter candidates for re-upload:
  - Any accession in spot_check_results.tsv with pct_diff > 10
  - Exclude samples already in PRJNA1464738 (pct_diff = 0 by construction)
  - Exclude samples with a PASS in PRJNA878528 (exact match already exists)
  - For each qualifying sample, use the Path from CP CSV
  - Pick WHICH existing SRR had pct_diff > 10 (prefer PRJNA491657 > PRJNA545312 as canonical)

Outputs: list of (SampleID, Path) to STDOUT, and writes
  misc_files/bacteroides_variation/reupload_candidates.tsv
"""
import csv, os

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

SPOT_TSV = os.path.join(BASE, "misc_files/bacteroides_variation/spot_check_results.tsv")
CP_CSV   = os.path.join(BASE, "document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv")
OUT_TSV  = os.path.join(BASE, "misc_files/bacteroides_variation/reupload_candidates.tsv")

THRESHOLD = 10.0

# Load full spot check: (SampleID, BioProject) -> pct_diff, status, SRRs
spot_rows = {}  # SampleID -> list of rows
with open(SPOT_TSV) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        sid = row['SampleID']
        spot_rows.setdefault(sid, []).append(row)

# Load CP CSV for Path, PRJNA1464738, PRJNA878528 columns
cp = {}
with open(CP_CSV) as f:
    for row in csv.DictReader(f):
        cp[row['SampleID']] = row

# Determine exclusions
excluded_1464 = set()
excluded_pass878 = set()
for sid, rows in spot_rows.items():
    cpr = cp.get(sid, {})
    if cpr.get('Shotgun_PRJNA1464738', '') not in ('', 'NA', None):
        excluded_1464.add(sid)
    # Check if PRJNA878528 has PASS
    for r in rows:
        if r['BioProject'] == 'PRJNA878528' and r['status'] == 'PASS':
            excluded_pass878.add(sid)

print(f"Excluded (PRJNA1464738, already exact): {len(excluded_1464)}")
print(f"Excluded (PRJNA878528 PASS, already exact): {len(excluded_pass878)}")
excluded = excluded_1464 | excluded_pass878

# Collect candidates: samples with any accession pct_diff > THRESHOLD, not excluded
candidates = {}
for sid, rows in spot_rows.items():
    if sid in excluded:
        continue
    for r in rows:
        try:
            pct = float(r['pct_diff'])
        except Exception:
            continue
        if pct > THRESHOLD:
            candidates[sid] = True

print(f"\nCandidates after exclusions (pct_diff > {THRESHOLD}%): {len(candidates)}")

# For each candidate, get Path and BioSample info
results = []
for sid in sorted(candidates):
    cpr = cp.get(sid, {})
    path = cpr.get('Path', '')
    acc_best = cpr.get('Accession for metabiosis', '')
    pct_best = cpr.get('Percent difference', '')
    # Which BioProjects had pct_diff > 10 for this sample?
    over10_bps = [r['BioProject'] for r in spot_rows.get(sid, [])
                  if float(r['pct_diff'] or 0) > THRESHOLD]
    results.append({
        'SampleID': sid,
        'Path': path,
        'Accession_for_metabiosis': acc_best,
        'Percent_difference_best': pct_best,
        'BioProjects_over10': ';'.join(over10_bps),
    })

# Write output TSV
with open(OUT_TSV, 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=results[0].keys(), delimiter='\t')
    writer.writeheader()
    writer.writerows(results)

print(f"Wrote {len(results)} rows to {OUT_TSV}")
print("\nFirst 10 candidates:")
for r in results[:10]:
    print(f"  {r['SampleID']:15s}  {r['Path'].split('/')[-1]}  over10_BPs={r['BioProjects_over10']}")
