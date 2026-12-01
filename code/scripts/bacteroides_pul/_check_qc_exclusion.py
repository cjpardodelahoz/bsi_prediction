import csv

# Source samples in the curated 10,360 MAGs
mags_nc = open('analyses/bacteroides_pul/isabl1_nc_mags.txt').read().splitlines()
nc_samples = set()
for mag in mags_nc:
    parts = mag.rsplit('_', 2)
    nc_samples.add(parts[0].rsplit('_', 1)[-1])

# All samples in the CP CSV (2022 total)
with open('document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv') as f:
    cp_samples = set(row['SampleID'] for row in csv.DictReader(f))

missing_from_nc = cp_samples - nc_samples  # 2022 - 1760 = 262 samples
print(f"CP CSV samples: {len(cp_samples)}")
print(f"Samples with >=1 curated MAG: {len(nc_samples)}")
print(f"Samples with NO curated MAG: {len(missing_from_nc)}")

# Check checkm2 full report — do these 262 samples appear there?
# (meaning they had MAGs that were generated but all failed QC)
ck_samples = set()
with open('analyses/bacteroides_pul/checkm2/quality_report.tsv') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        mag_name = row['Name']
        parts = mag_name.rsplit('_', 2)
        if len(parts) == 3 and parts[2].isdigit():
            ck_samples.add(parts[0].rsplit('_', 1)[-1])

print(f"\ncheckm2 report covers {len(ck_samples)} unique source samples")

in_ck = missing_from_nc & ck_samples
not_in_ck = missing_from_nc - ck_samples
print(f"Of the 262 missing samples:")
print(f"  Had MAGs in checkm2 (all failed QC): {len(in_ck)}")
print(f"  No MAGs in checkm2 at all (assembly yielded no bins): {len(not_in_ck)}")
if not_in_ck:
    print(f"  No-bins examples: {list(not_in_ck)[:10]}")
