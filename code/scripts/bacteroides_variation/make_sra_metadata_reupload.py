#!/usr/bin/env python3
"""
Build SRA_data sheet for re-upload candidates.

A sample is flagged for re-upload when its BEST available accession
(the "Accession for metabiosis" chosen in the CP CSV) still shows
pct_diff >= THRESHOLD -- meaning even the closest existing SRA version
has materially fewer reads than the local copy.

Source of candidates: reads_used_in_metabiosis_paper_..._CP.csv
                      (filter: "Percent difference" >= THRESHOLD)
BioSample accessions: queried from NCBI efetch using the best SRR per sample.
Instrument model:     derived from flowcell ID in the R1 filename
                      (verified by reading FASTQ headers on HPC).

Writes SRA_data sheet in document/manuscript/ncbi/SRA_metadata_acc_2.xlsx.
"""

import csv, os, re, time
import urllib.request
from openpyxl import load_workbook
from collections import Counter

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

CP_CSV   = os.path.join(BASE, "document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv")
REF_XLSX = os.path.join(BASE, "document/manuscript/ncbi/SRA_metadata_acc.xlsx")
OUT_XLSX = os.path.join(BASE, "document/manuscript/ncbi/SRA_metadata_acc_2.xlsx")

THRESHOLD = 10.0  # flag if best-accession pct_diff >= this value

# Instrument model by flowcell ID -- verified from FASTQ read headers on HPC.
# K00121/K00217 -> HiSeq 4000;  A00333 -> NovaSeq 6000
FLOWCELL_TO_MODEL = {
    "H2JT2BBXY": "Illumina HiSeq 4000",
    "H7LVCBBXY": "Illumina HiSeq 4000",
    "HCLN7BBXY": "Illumina HiSeq 4000",
    "HLJCJBBXX": "Illumina HiSeq 4000",
    "HLJKNBBXX": "Illumina HiSeq 4000",
    "HMYGCBBXX": "Illumina HiSeq 4000",
    "HMYHMBBXX": "Illumina HiSeq 4000",
    "HTM55BBXX": "Illumina HiSeq 4000",
    "HTYJ2BBXX": "Illumina HiSeq 4000",
    "HTYWHBBXX": "Illumina HiSeq 4000",
    "HV22HBBXX": "Illumina HiSeq 4000",
    "HVHY7BBXX": "Illumina HiSeq 4000",
    "HVKLWBBXX": "Illumina HiSeq 4000",
    "HW72NBBXX": "Illumina HiSeq 4000",
    "HW7LYBBXX": "Illumina HiSeq 4000",
    "HY2TCBBXX": "Illumina HiSeq 4000",
    "H3JNCDSX2": "Illumina NovaSeq 6000",
    "HGN33DMXX": "Illumina NovaSeq 6000",
    "HVYFLDSXY": "Illumina NovaSeq 6000",
}


def model_from_path(path):
    m = re.search(r'_([A-Z0-9]+)_R1\.fastq\.gz$', path)
    if m:
        fc = m.group(1)
        model = FLOWCELL_TO_MODEL.get(fc)
        if model:
            return model
        return f"UNKNOWN_FC:{fc}"
    return "UNKNOWN"


# --- Step 1: Filter CP CSV for best-accession pct_diff >= THRESHOLD ---
candidates = []
with open(CP_CSV) as f:
    for row in csv.DictReader(f):
        pd_str = row.get("Percent difference", "")
        if pd_str and pd_str not in ("NA", ""):
            try:
                if float(pd_str) >= THRESHOLD:
                    candidates.append(row)
            except ValueError:
                pass

print(f"Candidates (best-accession pct_diff >= {THRESHOLD}%): {len(candidates)}")

# --- Step 2: Query NCBI for BioSample accessions ---
srrs = [r["Accession for metabiosis"] for r in candidates]
BATCH_SIZE = 200
srr_meta = {}
for i in range(0, len(srrs), BATCH_SIZE):
    batch = [s for s in srrs[i:i + BATCH_SIZE] if s]
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        "?db=sra&rettype=runinfo&retmode=csv&id=" + ",".join(batch)
    )
    print(f"Querying NCBI for {len(batch)} SRRs...")
    time.sleep(1)
    resp = urllib.request.urlopen(url, timeout=60)
    raw = resp.read().decode("utf-8")
    # runinfo CSV has NO header -- parse by column position (0=Run, 25=BioSample)
    for line in raw.strip().splitlines():
        cols = line.split(",")
        if len(cols) < 26:
            continue
        run = cols[0].strip()
        if not run or run == "Run":
            continue
        srr_meta[run] = cols[25].strip()

missing = [s for s in srrs if s not in srr_meta]
if missing:
    print(f"WARNING: no BioSample returned for: {missing}")
else:
    print(f"BioSamples retrieved for all {len(srr_meta)} SRRs")

# --- Step 3: Read fixed metadata from reference xlsx ---
ref_wb = load_workbook(REF_XLSX)
ref_ws = ref_wb["SRA_data"]
header_ref = [cell.value for cell in ref_ws[1]]
fixed = {col: ref_ws.cell(row=2, column=i+1).value for i, col in enumerate(header_ref)}

# --- Step 4: Build rows ---
rows = []
for cand in candidates:
    srr  = cand["Accession for metabiosis"]
    sid  = cand["SampleID"]
    path = cand["Path"]

    fn_r1 = os.path.basename(path).replace(".gz", "")
    fn_r2 = fn_r1.replace("_R1.fastq", "_R2.fastq")
    biosample = srr_meta.get(srr, "")
    model     = model_from_path(path)

    if model.startswith("UNKNOWN"):
        print(f"WARNING: {sid} -- {model}")

    rows.append({
        "biosample_accession": biosample,
        "library_ID":          sid,
        "title":               "Stool sample of allo-HCT patient",
        "library_strategy":    fixed.get("library_strategy", "WGS"),
        "library_source":      fixed.get("library_source",   "METAGENOMIC"),
        "library_selection":   fixed.get("library_selection", "RANDOM"),
        "library_layout":      fixed.get("library_layout",    "paired"),
        "platform":            fixed.get("platform",          "ILLUMINA"),
        "instrument_model":    model,
        "design_description":  fixed.get("design_description", ""),
        "filetype":            fixed.get("filetype",           "fastq"),
        "filename":            fn_r1,
        "filename2":           fn_r2,
        "filename3":           None,
        "filename4":           None,
        "assembly":            None,
        "fasta_file":          None,
    })

# --- Step 5: Write SRA_data sheet ---
out_wb = load_workbook(OUT_XLSX)
out_ws = out_wb["SRA_data"]

# Clear existing data rows, keep header
for row in out_ws.iter_rows(min_row=2, max_row=out_ws.max_row):
    for cell in row:
        cell.value = None

header_out = [cell.value for cell in out_ws[1]]
for i, row_data in enumerate(rows, start=2):
    for j, col in enumerate(header_out, start=1):
        out_ws.cell(row=i, column=j).value = row_data.get(col) if col else None

out_wb.save(OUT_XLSX)
print(f"\nWrote {len(rows)} rows to SRA_data in {OUT_XLSX}")

for model, n in Counter(r["instrument_model"] for r in rows).most_common():
    print(f"  {model}: {n} samples")
print()
for r in rows:
    print(f"  {r['library_ID']:14s}  {r['biosample_accession']:14s}  {r['filename']}")
