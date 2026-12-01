#!/usr/bin/env python3
import csv

# Count all samples in spot_check with pct_diff > 10 (local > SRA)
spot = {}
with open('misc_files/bacteroides_variation/spot_check_results.tsv') as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        try:
            pct = float(row['pct_diff'])
            if pct > 10:
                sid = row['SampleID']
                spot.setdefault(sid, []).append({
                    'bp': row['BioProject'],
                    'pct': pct,
                    'status': row['status'],
                })
        except Exception:
            pass

print('Samples with ANY accession having pct_diff > 10%:', len(spot))

# Load CP CSV to see best-accession Percent difference
cp = {}
with open('document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv') as f:
    for row in csv.DictReader(f):
        cp[row['SampleID']] = {
            'pd':     row.get('Percent difference', ''),
            'acc':    row.get('Accession for metabiosis', ''),
            'p1464':  row.get('Shotgun_PRJNA1464738', ''),
            'p878':   row.get('Shotgun_PRJNA878528', ''),
        }

# Among samples with pct_diff > 10% in spot check,
# categorise why they don't appear in the 23 CP candidates
has_1464_count   = 0
has_pass878      = 0
has_pass_other   = 0
low_delta_better = 0
unexplained      = []

for sid, hits in spot.items():
    pd_str = cp.get(sid, {}).get('pd', '')
    p1464  = cp.get(sid, {}).get('p1464', '')
    p878   = cp.get(sid, {}).get('p878',  '')
    try:
        pd = float(pd_str) if pd_str else None
    except Exception:
        pd = None

    if pd is not None and pd >= 10:
        continue  # this IS one of the 23 candidates

    # Why is it excluded from the 23?
    if p1464 and p1464 not in ('', 'NA'):
        has_1464_count += 1
    elif p878 and p878 not in ('', 'NA'):
        has_pass878 += 1
    elif pd is not None and pd < 10 and pd > -30:
        # Has a better accession from a different BioProject with lower |delta|
        low_delta_better += 1
        unexplained.append((sid, pd, [h['bp'] for h in hits]))
    else:
        unexplained.append((sid, pd, [h['bp'] for h in hits]))

print('\nWhy samples with >10% spot check hits are NOT in the 23 candidates:')
print(f'  Have PRJNA1464738 (already uploaded from Isabl → pct_diff=0): {has_1464_count}')
print(f'  Have PRJNA878528 accession (chosen as best → lower delta):     {has_pass878}')
print(f'  Other (best accession has lower delta from another BioProject): {low_delta_better}')
print(f'  Unexplained (inspect):')
for x in unexplained:
    print(f'    {x[0]}: CP pd={x[1]}, >10% BPs={x[2]}')
