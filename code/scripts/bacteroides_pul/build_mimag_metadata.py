"""
Build the MIMAG BioSample metadata table for 10,360 MAGs.

One row per MAG. Fields:
  sample_name       : MAG ID (from isabl1_nc_mags.txt)
  sample_title      : (empty — skipped per user instruction)
  bioproject_accession: PRJNA1464738
  organism          : highest-resolution GTDB taxonomy (Species > Genus sp. > Family sp. > ...)
  isolate           : "MAG from stool with BioSample ID <source_BioSample>"
  collection_date   : year only (from mag_source_sample_years.csv)
  env_broad_scale   : Human feces
  env_local_scale   : Allo-HCT patient
  env_medium        : Feces
  geo_loc_name      : USA:New York
  isolation_source  : feces
  lat_lon           : 40.7641 N 73.9568 W
  derived_from      : source metagenome BioSample accession

Output:
  document/manuscript/ncbi/mimag_biosample_metadata.tsv
"""

import csv

BIOPROJECT = "PRJNA1464738"

# --- Load cgc_data taxonomy (unique per MAG — take first row) ---
mag_taxonomy = {}
with open("../bacteroides_metabiosis_paper/data/figure6/cgc_data.csv") as f:
    for row in csv.DictReader(f):
        m = row["Mag"]
        if m not in mag_taxonomy:
            mag_taxonomy[m] = {
                "Domain":  row["Domain"].strip(),
                "Phylum":  row["Phylum"].strip(),
                "Class":   row["Class"].strip(),
                "Order":   row["Order"].strip(),
                "Family":  row["Family"].strip(),
                "Genus":   row["Genus"].strip(),
                "Species": row["Species"].strip(),
            }

print(f"Unique MAGs with taxonomy: {len(mag_taxonomy)}")

def organism_name(t):
    """Return highest-resolution organism name from GTDB taxonomy dict."""
    sp = t["Species"]
    ge = t["Genus"]
    fa = t["Family"]
    or_ = t["Order"]
    cl = t["Class"]
    ph = t["Phylum"]
    dm = t["Domain"]
    if sp:
        return sp
    if ge:
        return f"{ge} sp."
    if fa:
        return f"{fa} bacterium"
    if or_:
        return f"{or_} bacterium"
    if cl:
        return f"{cl} bacterium"
    if ph:
        return f"{ph} bacterium"
    if dm:
        return f"{dm} bacterium"
    return "uncultured bacterium"

# --- Load source sample → BioSample ---
sample_bs = {}
with open("document/manuscript/ncbi/mag_source_sample_biosample.csv") as f:
    for row in csv.DictReader(f):
        sample_bs[row["SampleID"]] = row["BioSample"]

# --- Load source sample → collection year ---
sample_year = {}
with open("document/manuscript/ncbi/mag_source_sample_years.csv") as f:
    for row in csv.DictReader(f):
        sample_year[row["SampleID"]] = row["collection_year"]

# --- Build MIMAG table ---
mags = open("analyses/bacteroides_pul/isabl1_nc_mags.txt").read().splitlines()

COLUMNS = [
    "sample_name", "sample_title", "bioproject_accession", "organism",
    "isolate", "collection_date", "env_broad_scale", "env_local_scale",
    "env_medium", "geo_loc_name", "isolation_source", "lat_lon", "derived_from",
]

missing_tax = []
missing_bs  = []
missing_yr  = []

out = "document/manuscript/ncbi/mimag_biosample_metadata.tsv"
with open(out, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    for mag in mags:
        # Parse source sample ID
        parts = mag.rsplit("_", 2)
        sample_id = parts[0].rsplit("_", 1)[-1]

        # Taxonomy
        tax = mag_taxonomy.get(mag)
        if not tax:
            missing_tax.append(mag)
            organism = "uncultured bacterium"
        else:
            organism = organism_name(tax)

        # BioSample
        bs = sample_bs.get(sample_id, "")
        if not bs:
            missing_bs.append(mag)

        # Year
        yr = sample_year.get(sample_id, "")
        if not yr:
            missing_yr.append(mag)

        writer.writerow({
            "sample_name":          mag,
            "sample_title":         "",
            "bioproject_accession": BIOPROJECT,
            "organism":             organism,
            "isolate":              f"MAG from stool with BioSample ID {bs}" if bs else "",
            "collection_date":      yr,
            "env_broad_scale":      "Human feces",
            "env_local_scale":      "Allo-HCT patient",
            "env_medium":           "Feces",
            "geo_loc_name":         "USA:New York",
            "isolation_source":     "feces",
            "lat_lon":              "40.7641 N 73.9568 W",
            "derived_from":         bs,
        })

print(f"Rows written: {len(mags)}")
print(f"MAGs missing taxonomy: {len(missing_tax)}")
print(f"MAGs missing BioSample: {len(missing_bs)}")
print(f"MAGs missing year: {len(missing_yr)}")

# --- Summary stats ---
orgs = {}
for mag, tax in mag_taxonomy.items():
    lvl = "species" if tax["Species"] else ("genus" if tax["Genus"] else "higher")
    orgs[lvl] = orgs.get(lvl, 0) + 1
print(f"\nOrganism resolution: {orgs}")
print(f"Saved: {out}")
