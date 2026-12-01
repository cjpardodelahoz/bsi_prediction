#!/usr/bin/env python3
"""
Audit NCBI submission metadata for MAG coverage TSV and BioSample attributes.
Checks A–E as specified in the audit request.
"""
import re, os, glob, random
from collections import defaultdict

COVERAGE_FILE = "/Users/pardodc/projects/bsi_prediction/analyses/bacteroides_pul/mag_coverage.tsv"
MAG_LIST_FILE = "/Users/pardodc/projects/bsi_prediction/analyses/bacteroides_pul/isabl1_nc_mags.txt"
ATTRS_GLOB    = "/Users/pardodc/projects/bsi_prediction/document/manuscript/ncbi/mags/attributes*.tsv"

# ─── Load MAG list ───────────────────────────────────────────────────────────
with open(MAG_LIST_FILE) as f:
    mag_list = [l.strip() for l in f if l.strip()]
mag_list_set = set(mag_list)
print(f"MAG list: {len(mag_list)} entries, {len(mag_list_set)} unique")
mag_list_dup_set = {m for m in mag_list if mag_list.count(m) > 1}
print(f"  Duplicates in mag_list: {len(mag_list_dup_set)}")
if mag_list_dup_set:
    for m in sorted(mag_list_dup_set)[:20]:
        print(f"    {m}")

# ─── Load coverage TSV ───────────────────────────────────────────────────────
cov_data = {}   # mag_id -> coverage (float)
cov_raw_issues = []
with open(COVERAGE_FILE) as f:
    header = next(f)
    for i, line in enumerate(f, 2):
        parts = line.strip().split('\t')
        if len(parts) != 2:
            cov_raw_issues.append(f"Line {i}: unexpected column count {len(parts)}: {line.rstrip()!r}")
            continue
        mag_id, cov_str = parts
        try:
            cov = float(cov_str)
        except ValueError:
            cov_raw_issues.append(f"Line {i}: non-numeric coverage {cov_str!r} for {mag_id!r}")
            continue
        if mag_id in cov_data:
            cov_raw_issues.append(f"Line {i}: DUPLICATE mag_id {mag_id!r}")
        else:
            cov_data[mag_id] = cov

print()
print("=== A. COVERAGE TSV INTEGRITY ===")
print(f"Data rows parsed: {len(cov_data)} (expected 10360)")
print(f"  {'PASS' if len(cov_data)==10360 else 'FAIL'}: row count")
print(f"Parse/dup issues: {len(cov_raw_issues)}")
for x in cov_raw_issues[:20]:
    print(f"  {x}")

below1  = sorted([(m, c) for m, c in cov_data.items() if c < 1],   key=lambda x: x[1])
above5k = sorted([(m, c) for m, c in cov_data.items() if c > 5000], key=lambda x: -x[1])
print(f"\nCoverage < 1x: {len(below1)}")
for m, c in below1[:20]:
    print(f"  {m}\t{c}")
print(f"Coverage > 5000x: {len(above5k)}")
for m, c in above5k[:20]:
    print(f"  {m}\t{c}")

missing_from_cov = mag_list_set - set(cov_data.keys())
extra_in_cov     = set(cov_data.keys()) - mag_list_set
print(f"\nMAGs in list but NOT in coverage: {len(missing_from_cov)}")
for m in sorted(missing_from_cov)[:50]:
    print(f"  {m}")
print(f"MAGs in coverage but NOT in list: {len(extra_in_cov)}")
for m in sorted(extra_in_cov)[:50]:
    print(f"  {m}")

# ─── Load all attributes TSV files ───────────────────────────────────────────
attrs_files = sorted(glob.glob(ATTRS_GLOB))
print()
print("=== B. BIOSAMPLE <-> SAMPLE_NAME CORRESPONDENCE ===")
print(f"Attributes files found: {len(attrs_files)}")

sample_to_accession = {}  # sample_name -> accession
accession_to_sample = {}  # accession   -> sample_name
dup_sample_names = []
dup_accessions   = []

for fpath in attrs_files:
    with open(fpath) as f:
        hdr = next(f).strip().split('\t')
        try:
            acc_idx  = hdr.index('accession')
            samp_idx = hdr.index('sample_name')
        except ValueError as e:
            print(f"  ERROR in {os.path.basename(fpath)}: {e}")
            continue
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) <= max(acc_idx, samp_idx):
                continue
            acc  = parts[acc_idx].strip()
            samp = parts[samp_idx].strip()
            if not acc or not samp:
                continue
            if samp in sample_to_accession:
                dup_sample_names.append((samp, sample_to_accession[samp], acc))
            else:
                sample_to_accession[samp] = acc
            if acc in accession_to_sample:
                dup_accessions.append((acc, accession_to_sample[acc], samp))
            else:
                accession_to_sample[acc] = samp

print(f"Total unique (sample_name) entries: {len(sample_to_accession)}")
print(f"Total unique (accession) entries:   {len(accession_to_sample)}")
print(f"Duplicate sample_names (same sample -> multiple accessions): {len(dup_sample_names)}")
for x in dup_sample_names[:20]:
    print(f"  {x}")
print(f"Duplicate accessions (same accession -> multiple samples): {len(dup_accessions)}")
for x in dup_accessions[:20]:
    print(f"  {x}")

cov_not_in_attrs = set(cov_data.keys()) - set(sample_to_accession.keys())
attrs_not_in_cov = set(sample_to_accession.keys()) - set(cov_data.keys())
mag_not_in_attrs = mag_list_set - set(sample_to_accession.keys())

print(f"\nMAGs in coverage NOT in any attributes file: {len(cov_not_in_attrs)}")
for m in sorted(cov_not_in_attrs)[:50]:
    print(f"  {m}")
print(f"MAGs in attributes NOT in coverage: {len(attrs_not_in_cov)}")
for m in sorted(attrs_not_in_cov)[:50]:
    print(f"  {m}")
print(f"MAGs in mag_list NOT in any attributes file: {len(mag_not_in_attrs)}")
for m in sorted(mag_not_in_attrs)[:50]:
    print(f"  {m}")

# ─── C. MAG ID naming pattern ─────────────────────────────────────────────────
print()
print("=== C. MAG ID NAMING PATTERN VALIDATION ===")

# Expected patterns:
#   regular:         {patient}_{sample}_{C}_{N}
#   pt_with_samples: pt_with_samples_{...}_{sample}_{C}_{N}
#   FMT:             FMT.XXXX_FMT.XXXXYZ_C_N  (handled by regular pattern)
PAT_PTS     = re.compile(r'^(pt_with_samples_(?:[^_]+_)*[^_]+)_([^_]+)_(C|circular|linear)_(\d+)$')
PAT_REGULAR = re.compile(r'^(.+?)_(.+?)_(C|circular|linear)_(\d+)$')

bad_pattern             = []
patient_sample_mismatch = []
fmt_mags_list           = []
pts_mags_list           = []
regular_mags_list       = []

for mag in mag_list:
    if mag.startswith('pt_with_samples_'):
        m = PAT_PTS.match(mag)
        if m:
            pts_mags_list.append(mag)
        else:
            bad_pattern.append(mag)
        continue
    m = PAT_REGULAR.match(mag)
    if m:
        patient = m.group(1)
        sample  = m.group(2)
        if mag.startswith('FMT'):
            fmt_mags_list.append(mag)
        else:
            regular_mags_list.append(mag)
        if not sample.startswith(patient):
            patient_sample_mismatch.append((mag, patient, sample))
        continue
    bad_pattern.append(mag)

print(f"Regular MAGs:           {len(regular_mags_list)}")
print(f"FMT MAGs:               {len(fmt_mags_list)}")
print(f"pt_with_samples MAGs:   {len(pts_mags_list)}")
print(f"Total accounted for:    {len(regular_mags_list)+len(fmt_mags_list)+len(pts_mags_list)}")
print(f"\nMAGs not matching either pattern: {len(bad_pattern)}")
for m in bad_pattern[:50]:
    print(f"  {m}")
print(f"\nRegular/FMT MAGs where sample doesn't start with patient prefix: {len(patient_sample_mismatch)}")
for m, p, s in patient_sample_mismatch[:50]:
    print(f"  {m}  patient={p}  sample={s}")

# ─── D. Coverage spot-check ───────────────────────────────────────────────────
print()
print("=== D. COVERAGE SPOT-CHECK (20 MAGs) ===")
random.seed(42)
sample20 = (
    random.sample(regular_mags_list, min(12, len(regular_mags_list))) +
    random.sample(fmt_mags_list,     min(4,  len(fmt_mags_list)))     +
    random.sample(pts_mags_list,     min(4,  len(pts_mags_list)))
)
print(f"{'mag_id':<55} {'coverage':>10}  inferred_source_sample")
print("-" * 90)
for mag in sorted(sample20):
    cov_val = cov_data.get(mag, "MISSING")
    if mag.startswith('pt_with_samples_'):
        tokens = mag.split('_')
        c_idx = next((i for i, t in enumerate(tokens) if t in ('C','circular','linear')), None)
        source = tokens[c_idx - 1] if (c_idx and c_idx >= 1) else "?"
    else:
        m = PAT_REGULAR.match(mag)
        source = m.group(2) if m else "?"
    print(f"{mag:<55} {str(cov_val):>10}  {source}")

# ─── E. FASTA filename safety ─────────────────────────────────────────────────
print()
print("=== E. FASTA FILENAME SAFETY ===")
bad_chars = re.compile(r'[/\\ \t\n\r*?<>|:"\'`]')
filename_issues = [mag for mag in mag_list if bad_chars.search(mag)]
print(f"MAG IDs with filename-unsafe characters: {len(filename_issues)}")
for m in filename_issues[:30]:
    print(f"  {repr(m)}")

# ─── FINAL SUMMARY ────────────────────────────────────────────────────────────
print()
print("=" * 60)
print("FINAL VERDICT SUMMARY")
print("=" * 60)
checks = {
    "A1: Coverage row count = 10360":            len(cov_data) == 10360,
    "A2: No parse/dup issues in coverage":       len(cov_raw_issues) == 0,
    "A3: No coverage < 1x":                      len(below1) == 0,
    "A4: No coverage > 5000x":                   len(above5k) == 0,
    "A5: All mag_list MAGs in coverage":         len(missing_from_cov) == 0,
    "A6: No extra MAGs in coverage vs list":     len(extra_in_cov) == 0,
    "B1: All cov MAGs found in attributes":      len(cov_not_in_attrs) == 0,
    "B2: No attrs MAGs missing from coverage":   len(attrs_not_in_cov) == 0,
    "B3: All mag_list MAGs in attributes":       len(mag_not_in_attrs) == 0,
    "B4: No duplicate sample_names":             len(dup_sample_names) == 0,
    "B5: No duplicate accessions":               len(dup_accessions) == 0,
    "C1: All MAGs match expected patterns":      len(bad_pattern) == 0,
    "C2: Patient-sample prefix consistency":     len(patient_sample_mismatch) == 0,
    "E1: All MAG IDs filename-safe":             len(filename_issues) == 0,
}
all_pass = True
for check, passed in checks.items():
    status = "PASS" if passed else "FAIL"
    if not passed:
        all_pass = False
    print(f"  [{status}] {check}")

print()
print("OVERALL:", "READY FOR SUBMISSION" if all_pass else "ISSUES FOUND")
