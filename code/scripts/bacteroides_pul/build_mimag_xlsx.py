"""
Build the corrected MIMAG BioSample xlsx template with:
  - ENVO ontology terms for env_broad_scale, env_local_scale, env_medium
  - isolate = MAG ID (NCBI standard for MAGs)
  - derived_from = source metagenome BioSample
  - organism = NCBI-canonical name where possible
      For GTDB-suffixed genera (e.g., Clostridium_AQ, Blautia_A):
        1. Try exact GTDB name in NCBI taxonomy
        2. Try genus with suffix stripped (e.g., Clostridium innocuum)
        3. Use NCBI canonical scientific name if found, else keep GTDB name

Outputs:
  document/manuscript/ncbi/gtdb_to_ncbi_organism_map.csv  (lookup table)
  document/manuscript/ncbi/mimag_biosample_metadata.xlsx   (populated template)
"""

import csv, json, re, time, urllib.request, urllib.parse
import openpyxl
from collections import Counter

# ── NCBI helpers ──────────────────────────────────────────────────────────────

def ncbi_esearch(term, retries=3):
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        f"?db=taxonomy&term={urllib.parse.quote(term)}&retmode=json&retmax=1"
    )
    for _ in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=15) as r:
                data = json.load(r)
            ids = data["esearchresult"]["idlist"]
            return ids[0] if ids else None
        except Exception:
            time.sleep(2)
    return None

def ncbi_esummary_name(taxid, retries=3):
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        f"?db=taxonomy&id={taxid}&retmode=json"
    )
    for _ in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=15) as r:
                data = json.load(r)
            return data["result"][str(taxid)]["scientificname"]
        except Exception:
            time.sleep(2)
    return None

def lookup_ncbi_name(gtdb_name):
    """Return (ncbi_name, strategy) for a GTDB organism name."""
    # Tier 1: exact name
    taxid = ncbi_esearch(f'"{gtdb_name}"[Scientific Name]')
    time.sleep(0.35)
    if taxid:
        ncbi = ncbi_esummary_name(taxid)
        time.sleep(0.35)
        return (ncbi or gtdb_name, "exact")

    # Tier 2: strip GTDB genus suffix (e.g. Blautia_A -> Blautia)
    parts = gtdb_name.split()
    if parts and "_" in parts[0]:
        genus_clean = parts[0].split("_")[0]
        clean_name = genus_clean + (" " + " ".join(parts[1:]) if len(parts) > 1 else "")
        taxid = ncbi_esearch(f'"{clean_name}"[Scientific Name]')
        time.sleep(0.35)
        if taxid:
            ncbi = ncbi_esummary_name(taxid)
            time.sleep(0.35)
            return (ncbi or clean_name, "suffix_stripped")

    return (gtdb_name, "gtdb_only")

# Placeholder genus prefixes used by GTDB for unnamed lineages
_PLACEHOLDER_PREFIXES = (
    "CAG-", "UBA", "GCA-", "GCF-", "UMGS", "SGB", "MGS", "MGYG",
    "GTDB-", "MSP", "PEB",
)

def _is_placeholder(name):
    """True if a taxonomic rank name is a GTDB placeholder clade.
    Catches: CAG-*, UBA*, GCA-*, and alphanumeric codes like AF33-28, CABSIM01.
    Linnaean rank names never contain digits; GTDB clade codes always do.
    """
    base = name.split("_")[0]
    if any(base.startswith(p) for p in _PLACEHOLDER_PREFIXES):
        return True
    if re.search(r'\d', base):
        return True
    return False

# backward-compat alias
_is_placeholder_genus = _is_placeholder

def _strip_gtdb_suffix(word):
    """Strip a GTDB clade suffix from a single taxonomic word.
    'Blautia_A' -> 'Blautia',  'salivarius_E' -> 'salivarius',
    'concisus_AW' -> 'concisus', 'Eubacterium_I' -> 'Eubacterium'
    """
    return word.split("_")[0] if "_" in word else word

def _ncbi_genus(genus, ncbi_map):
    """Return the NCBI-safe genus name, stripping GTDB suffix if needed."""
    # Check if genus+sp. has a mapping (e.g. 'Blautia_A sp.' -> 'Blautia sp.')
    sp_key = genus + " sp."
    if sp_key in ncbi_map:
        mapped = ncbi_map[sp_key].replace(" sp.", "")
        return _strip_gtdb_suffix(mapped)   # strip residual suffix if map was unchanged
    # Strip GTDB suffix
    if "_" in genus:
        return genus.split("_")[0]
    return genus

# ── Load unique organism names from cgc_data ─────────────────────────────────

def organism_name(t, ncbi_map=None):
    """Return the best NCBI-compatible organism name from a GTDB taxonomy dict.

    Cleanup tiers (applied in order):
    1. If species epithet is accession-style (sp + digits): fall to genus level;
       if genus is a placeholder, fall to lineage (skipping placeholder ranks).
    2. Use NCBI-mapped canonical name only if it is free of GTDB artefacts (_X).
    3. Strip GTDB suffixes from every word (genus and all epithet words).
    4. At genus level: if placeholder, fall to lineage; else return "Genus sp."
    5. Lineage fallback uses the first non-placeholder family/order/class/phylum.
    """
    sp  = t["Species"].strip()
    ge  = t["Genus"].strip()
    fa  = t["Family"].strip()
    or_ = t["Order"].strip()
    cl  = t["Class"].strip()
    ph  = t["Phylum"].strip()
    dm  = t["Domain"].strip()

    def _lineage_fallback():
        """Return the best family+ bacterium name, skipping placeholder ranks."""
        for rank in [fa, or_, cl, ph, dm]:
            if rank and not _is_placeholder(rank.split("_")[0]):
                return f"{_strip_gtdb_suffix(rank)} bacterium"
        return "uncultured bacterium"

    if sp:
        parts = sp.split()
        # Check for accession-style epithet (sp + digits) -> genus level
        if len(parts) >= 2 and re.match(r'sp\d+$', parts[-1]):
            genus = ge
            if _is_placeholder(genus.split("_")[0]):
                return _lineage_fallback()
            ncbi_ge = _ncbi_genus(genus, ncbi_map or {})
            return f"{ncbi_ge} sp."

        # Use NCBI-mapped canonical name only when it has no residual GTDB suffixes
        if ncbi_map and sp in ncbi_map:
            mapped = ncbi_map[sp]
            if not re.search(r'_[A-Z]', mapped):
                return mapped

        # Strip GTDB suffixes from every word (genus and all epithet words)
        return " ".join(_strip_gtdb_suffix(p) for p in parts)

    if ge:
        if _is_placeholder(ge.split("_")[0]):
            return _lineage_fallback()
        ncbi_ge = _ncbi_genus(ge, ncbi_map or {})
        return f"{ncbi_ge} sp."
    return _lineage_fallback()

mag_taxonomy = {}
with open("../bacteroides_metabiosis_paper/data/figure6/cgc_data.csv") as f:
    for row in csv.DictReader(f):
        m = row["Mag"]
        if m not in mag_taxonomy:
            mag_taxonomy[m] = {k: row[k] for k in ("Domain","Phylum","Class","Order","Family","Genus","Species")}

def raw_gtdb_name(t):
    """Return raw GTDB organism name — no suffix stripping — for scoping NCBI lookups.
    Accession-style epithets (sp + digits) are converted to genus-level (Genus_X sp.)
    so we look up the genus mapping rather than the specific accession code.
    """
    sp = t["Species"].strip()
    ge = t["Genus"].strip()
    if sp:
        parts = sp.split()
        if len(parts) >= 2 and re.match(r'sp\d+$', parts[-1]):
            return f"{ge} sp." if ge else "uncultured bacterium"
        return sp
    if ge:   return f"{ge} sp."
    return "uncultured bacterium"

# Collect GTDB names (preserving suffixes) to scope NCBI lookup
raw_org_names = Counter(raw_gtdb_name(t) for t in mag_taxonomy.values())
gtdb_suffixed = {o for o in raw_org_names if any("_" in w for w in o.split()[:1])}
print(f"Unique GTDB organism names (pre-cleanup): {len(raw_org_names)}")
print(f"GTDB-suffixed names to resolve via NCBI: {len(gtdb_suffixed)}")

# ── NCBI taxonomy lookup for GTDB-suffixed names ─────────────────────────────

ncbi_map = {}   # gtdb_name -> ncbi_name
strategies = {}

LOOKUP_TABLE = "document/manuscript/ncbi/gtdb_to_ncbi_organism_map.csv"

import os
if os.path.exists(LOOKUP_TABLE):
    # Load existing lookup table (avoids re-querying NCBI on re-runs)
    with open(LOOKUP_TABLE) as f:
        for row in csv.DictReader(f):
            ncbi_map[row["gtdb_name"]] = row["ncbi_name"]
            strategies[row["gtdb_name"]] = row["strategy"]
    new_names = gtdb_suffixed - set(ncbi_map)
    print(f"Loaded {len(ncbi_map)} entries from existing lookup table.")
    if new_names:
        print(f"Querying NCBI for {len(new_names)} new names...")
        for i, org in enumerate(sorted(new_names)):
            ncbi_name, strategy = lookup_ncbi_name(org)
            ncbi_map[org] = ncbi_name
            strategies[org] = strategy
            if (i + 1) % 20 == 0 or i == len(new_names) - 1:
                print(f"  {i+1}/{len(new_names)} done")
else:
    print(f"Querying NCBI taxonomy for {len(gtdb_suffixed)} GTDB-suffixed names...")
    for i, org in enumerate(sorted(gtdb_suffixed)):
        ncbi_name, strategy = lookup_ncbi_name(org)
        ncbi_map[org] = ncbi_name
        strategies[org] = strategy
        if (i + 1) % 20 == 0 or i == len(gtdb_suffixed) - 1:
            print(f"  {i+1}/{len(gtdb_suffixed)} done")

# Save/update lookup table
lookup_out = LOOKUP_TABLE
with open(lookup_out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gtdb_name", "ncbi_name", "strategy", "changed"])
    for org in sorted(gtdb_suffixed):
        ncbi = ncbi_map[org]
        w.writerow([org, ncbi, strategies[org], "yes" if ncbi != org else "no"])

changed = sum(1 for o in gtdb_suffixed if ncbi_map[o] != o)
print(f"\nNames updated to NCBI canonical: {changed}/{len(gtdb_suffixed)}")
print(f"Names kept as GTDB (not in NCBI): {len(gtdb_suffixed) - changed}")
print(f"Lookup table saved: {lookup_out}")

# ── Load supporting data ──────────────────────────────────────────────────────

sample_bs = {}
with open("document/manuscript/ncbi/mag_source_sample_biosample.csv") as f:
    for row in csv.DictReader(f):
        sample_bs[row["SampleID"]] = row["BioSample"]

sample_year = {}
with open("document/manuscript/ncbi/mag_source_sample_years.csv") as f:
    for row in csv.DictReader(f):
        sample_year[row["SampleID"]] = row["collection_year"]

mags = open("analyses/bacteroides_pul/isabl1_nc_mags.txt").read().splitlines()

# ── Build rows ────────────────────────────────────────────────────────────────

ENVO_BROAD  = "human-associated habitat [ENVO:00009003]"
ENVO_LOCAL  = "human gut [ENVO:00004980]"
ENVO_MEDIUM = "feces [ENVO:00007190]"
GEO         = "USA:New York"
LAT_LON     = "40.7641 N 73.9568 W"
BIOPROJECT  = "PRJNA1464738"

rows = []
for mag in mags:
    parts = mag.rsplit("_", 2)
    sample_id = parts[0].rsplit("_", 1)[-1]

    tax = mag_taxonomy.get(mag, {})
    # organism_name now incorporates all cleanup: accession epithet rollback,
    # placeholder genus fallback, GTDB suffix stripping, and ncbi_map lookup
    ncbi_org = organism_name(tax, ncbi_map) if tax else "uncultured bacterium"

    bs = sample_bs.get(sample_id, "")
    yr = sample_year.get(sample_id, "")

    rows.append({
        "*sample_name":          mag,
        "sample_title":          "",
        "bioproject_accession":  BIOPROJECT,
        "*organism":             ncbi_org,
        "*isolate":              mag,
        "*collection_date":      yr,
        "*env_broad_scale":      ENVO_BROAD,
        "*env_local_scale":      ENVO_LOCAL,
        "*env_medium":           ENVO_MEDIUM,
        "*geo_loc_name":         GEO,
        "*isolation_source":     "feces",
        "*lat_lon":              LAT_LON,
        "derived_from":          bs,
    })

# Resolution summary
org_counts = Counter(r["*organism"] for r in rows)
sp_level  = sum(1 for o in org_counts if len(o.split()) == 2 and not o.endswith(" sp.") and not o.endswith(" bacterium"))
gen_level = sum(1 for o in org_counts if o.endswith(" sp."))
fam_level = sum(1 for o in org_counts if o.endswith(" bacterium"))
sp_mags   = sum(c for o, c in org_counts.items() if len(o.split()) == 2 and not o.endswith(" sp.") and not o.endswith(" bacterium"))
gen_mags  = sum(c for o, c in org_counts.items() if o.endswith(" sp."))
fam_mags  = sum(c for o, c in org_counts.items() if o.endswith(" bacterium"))
print(f"\nOrganism resolution:")
print(f"  Species level: {sp_mags} MAGs ({sp_level} unique names)")
print(f"  Genus level:   {gen_mags} MAGs ({gen_level} unique names)")
print(f"  Family+:       {fam_mags} MAGs ({fam_level} unique names)")
print(f"Total rows: {len(rows)}")

# ── Populate xlsx template ────────────────────────────────────────────────────

wb = openpyxl.load_workbook("document/manuscript/ncbi/MIMAG.human-gut.6.0.xlsx")
ws = wb.active

# Find header row and build column index
header_row_idx = None
col_index = {}
for i, row in enumerate(ws.iter_rows(values_only=True), start=1):
    if row[0] and not str(row[0]).startswith("#"):
        header_row_idx = i
        for j, val in enumerate(row, start=1):
            if val:
                col_index[val] = j
        break

print(f"Header at row {header_row_idx}, {len(col_index)} columns indexed")

# Write data rows starting after header
for row_offset, data in enumerate(rows):
    row_num = header_row_idx + 1 + row_offset
    for field, value in data.items():
        col = col_index.get(field)
        if col:
            ws.cell(row=row_num, column=col, value=value)

xlsx_out = "document/manuscript/ncbi/mimag_biosample_metadata.xlsx"
wb.save(xlsx_out)
print(f"Saved: {xlsx_out}  ({len(rows)} data rows, starting at row {header_row_idx + 1})")
