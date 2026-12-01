import csv

# Load MAG list and parse source sample IDs
mags = open('analyses/bacteroides_pul/isabl1_nc_mags.txt').read().splitlines()
mag_to_sample = {}
for mag in mags:
    parts = mag.rsplit('_', 2)
    candidate = parts[0]
    sample_id = candidate.rsplit('_', 1)[-1]
    mag_to_sample[mag] = sample_id

source_samples = set(mag_to_sample.values())
print(f"MAGs: {len(mags)}")
print(f"Unique source samples: {len(source_samples)}")

# Load CP CSV
cp_rows = {}
with open('document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv') as f:
    reader = csv.DictReader(f)
    for row in reader:
        cp_rows[row['SampleID']] = row

print(f"\nCP CSV rows: {len(cp_rows)}")

# Check source samples against CP CSV
in_cp = source_samples & set(cp_rows)
not_in_cp = source_samples - set(cp_rows)
print(f"Source samples found in CP CSV: {len(in_cp)}")
print(f"Source samples NOT in CP CSV: {len(not_in_cp)}")
if not_in_cp:
    print("  Examples:", list(not_in_cp)[:10])

# Of the samples in CP CSV, check accession coverage
has_srr = 0
no_accession = []
best_acc_col = 'Accession for metabiosis'

sample_to_acc = {}
for sid in in_cp:
    row = cp_rows[sid]
    best = row[best_acc_col].strip()
    sample_to_acc[sid] = best
    if best and best != 'NA':
        has_srr += 1
    else:
        no_accession.append(sid)

print(f"\nAmong {len(in_cp)} source samples in CP CSV:")
print(f"  Have a best SRR accession: {has_srr}")
print(f"  No accession (NA): {len(no_accession)}")
if no_accession:
    print("  Examples:", no_accession[:5])

# MAGs per source sample coverage
mags_with_acc = sum(1 for mag, sid in mag_to_sample.items() if sample_to_acc.get(sid, 'NA') not in ('', 'NA'))
mags_without_acc = sum(1 for mag, sid in mag_to_sample.items() if sample_to_acc.get(sid, 'NA') in ('', 'NA'))
print(f"\nMAGs whose source sample has a SRR: {mags_with_acc}")
print(f"MAGs whose source sample has NO SRR: {mags_without_acc}")

# Check if cgc_data.csv (taxonomy + quality) exists
import os
cgc_path = '../bacteroides_metabiosis_paper/data/figure6/cgc_data.csv'
if os.path.exists(cgc_path):
    with open(cgc_path) as f:
        cgc_rows = list(csv.DictReader(f))
    print(f"\ncgc_data.csv rows: {len(cgc_rows)}")
    print("Columns:", list(cgc_rows[0].keys())[:10])
else:
    print(f"\ncgc_data.csv NOT found at {cgc_path}")

# Check checkm2 quality report
checkm2_path = 'analyses/bacteroides_pul/checkm2/quality_report.tsv'
if os.path.exists(checkm2_path):
    with open(checkm2_path) as f:
        ck_rows = list(csv.DictReader(f, delimiter='\t'))
    print(f"\ncheckm2 quality_report.tsv rows: {len(ck_rows)}")
    print("Columns:", list(ck_rows[0].keys())[:8])
else:
    print(f"\ncheckm2 quality_report.tsv NOT found at {checkm2_path}")
