"""
Extract collection year for each MAG source sample.

Reads:
  - data/tCastoriPatientDictionaryWithDatesAndOtherStudiesPatientId.txt
      Columns used: cmicId, referenceDate (HCT date)
      MRN column is intentionally NOT read (only cmicId and referenceDate
      are accessed by column name; all other columns are skipped).
  - data/tblASVsamples.csv
      Columns used: SampleID, PatientID, DayRelativeToNearestHCT
  - analyses/bacteroides_pul/isabl1_nc_mags.txt

Collection date = referenceDate + DayRelativeToNearestHCT days.
Only the year is retained from the computed date.

Output:
  document/manuscript/ncbi/mag_source_sample_years.csv
  Columns: SampleID, collection_year
"""

import csv
from datetime import datetime, timedelta
from collections import defaultdict

# --- Load HCT reference dates (only cmicId and referenceDate columns) ---
# MRN and all other columns are never read.
patient_ref_date = {}
with open("data/tCastoriPatientDictionaryWithDatesAndOtherStudiesPatientId.txt") as f:
    reader = csv.DictReader(f)
    for row in reader:
        cmic = row["cmicId"].strip()
        ref_raw = row["referenceDate"].strip()
        if cmic and ref_raw:
            patient_ref_date[cmic] = datetime.fromisoformat(ref_raw.split()[0])
print(f"Patients with reference date: {len(patient_ref_date)}")

# --- Load sample metadata (only needed columns) ---
sample_info = {}  # SampleID -> (PatientID, DayRelativeToNearestHCT)
with open("data/tblASVsamples.csv") as f:
    reader = csv.DictReader(f)
    for row in reader:
        sid = row["SampleID"].strip()
        pid = row["PatientID"].strip()
        day_raw = row["DayRelativeToNearestHCT"].strip()
        if day_raw not in ("", "NA", "None"):
            sample_info[sid] = (pid, float(day_raw))
print(f"Samples in tblASVsamples: {len(sample_info)}")

# --- Parse MAG source samples ---
mags = open("analyses/bacteroides_pul/isabl1_nc_mags.txt").read().splitlines()
source_samples = set()
for mag in mags:
    parts = mag.rsplit("_", 2)
    source_samples.add(parts[0].rsplit("_", 1)[-1])
print(f"Unique MAG source samples: {len(source_samples)}")

# --- Compute collection year for each source sample ---
result = {}
missing_sample = []
missing_date = []

for sid in source_samples:
    if sid not in sample_info:
        missing_sample.append(sid)
        continue
    pid, day_offset = sample_info[sid]
    if pid not in patient_ref_date:
        missing_date.append(sid)
        continue
    collection_date = patient_ref_date[pid] + timedelta(days=day_offset)
    result[sid] = collection_date.year

print(f"\nSource samples with collection year: {len(result)}")
print(f"Source samples not in tblASVsamples: {len(missing_sample)}")
print(f"Source samples with no patient reference date: {len(missing_date)}")

# --- Year distribution ---
year_counts = defaultdict(int)
for yr in result.values():
    year_counts[yr] += 1
print("\nYear distribution:")
for yr in sorted(year_counts):
    print(f"  {yr}: {year_counts[yr]}")

# --- Save ---
out = "document/manuscript/ncbi/mag_source_sample_years.csv"
with open(out, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["SampleID", "collection_year"])
    for sid, yr in sorted(result.items()):
        writer.writerow([sid, yr])
print(f"\nSaved: {out}")
