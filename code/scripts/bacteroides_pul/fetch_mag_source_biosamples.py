"""
Build a sample_id -> BioSample accession mapping for all 1,760 MAG source samples.

Step 1: Load BioSamples already known from the PRJNA1464738 metadata file
        (metadata-16180550-processed-ok.tsv, library_ID = SampleID).
Step 2: For the remaining samples, get their SRR from the CP CSV and fetch
        BioSample accessions from NCBI efetch in batches of 200.

Output:
  document/manuscript/ncbi/mag_source_sample_biosample.csv
  Columns: SampleID, SRR, BioSample
"""

import csv
import time
import urllib.request
import sys

# --- Load MAG source samples and their SRRs from CP CSV ---
mags = open("analyses/bacteroides_pul/isabl1_nc_mags.txt").read().splitlines()
source_samples = set()
for mag in mags:
    parts = mag.rsplit("_", 2)
    source_samples.add(parts[0].rsplit("_", 1)[-1])

sample_srr = {}
with open("document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv") as f:
    for row in csv.DictReader(f):
        sid = row["SampleID"]
        srr = row["Accession for metabiosis"].strip()
        if sid in source_samples and srr and srr != "NA":
            sample_srr[sid] = srr

print(f"Source samples: {len(source_samples)}")
print(f"Source samples with SRR in CP CSV: {len(sample_srr)}")

# --- Step 1: BioSamples already known from PRJNA1464738 metadata ---
known_bs = {}
with open("document/manuscript/ncbi/metadata-16180550-processed-ok.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        sid = row["library_ID"].strip()
        bsam = row["biosample_accession"].strip()
        if sid in source_samples and bsam:
            known_bs[sid] = bsam

print(f"BioSamples from local metadata: {len(known_bs)}")

# --- Step 2: Fetch BioSamples for remaining samples via NCBI efetch ---
need_fetch = {sid: srr for sid, srr in sample_srr.items() if sid not in known_bs}
print(f"Samples needing NCBI efetch: {len(need_fetch)}")

BATCH_SIZE = 200
fetched_bs = {}
items = list(need_fetch.items())

for i in range(0, len(items), BATCH_SIZE):
    batch = items[i : i + BATCH_SIZE]
    srrs = [srr for _, srr in batch]
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=sra&rettype=runinfo&retmode=csv&id={','.join(srrs)}"
    )
    try:
        with urllib.request.urlopen(url, timeout=60) as resp:
            content = resp.read().decode()
        # runinfo CSV: no header, col 0 = Run, col 25 = BioSample
        srr_to_bs = {}
        for line in content.strip().splitlines():
            parts = line.split(",")
            if len(parts) > 25:
                run = parts[0].strip()
                bs = parts[25].strip()
                if run.startswith("SRR") and bs.startswith("SAMN"):
                    srr_to_bs[run] = bs
        # Map back to sample IDs
        for sid, srr in batch:
            if srr in srr_to_bs:
                fetched_bs[sid] = srr_to_bs[srr]
    except Exception as e:
        print(f"  Error on batch {i//BATCH_SIZE + 1}: {e}", file=sys.stderr)
    done = min(i + BATCH_SIZE, len(items))
    print(f"  Batch {i//BATCH_SIZE + 1}: fetched {done}/{len(items)}, got {len(srr_to_bs)} SRR→BS mappings")
    time.sleep(1)

print(f"BioSamples fetched from NCBI: {len(fetched_bs)}")

# --- Combine and save ---
combined = {**known_bs, **fetched_bs}
missing = source_samples - set(combined)
print(f"\nTotal BioSamples resolved: {len(combined)}")
print(f"Source samples still missing BioSample: {len(missing)}")
if missing:
    print("  Missing examples:", list(missing)[:5])

out = "document/manuscript/ncbi/mag_source_sample_biosample.csv"
with open(out, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["SampleID", "SRR", "BioSample"])
    for sid in sorted(combined):
        writer.writerow([sid, sample_srr.get(sid, ""), combined[sid]])
print(f"\nSaved: {out}")
