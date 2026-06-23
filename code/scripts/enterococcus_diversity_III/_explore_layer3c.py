#!/usr/bin/env python3
"""
Detailed eggNOG Layer 3 analysis for QMD update.
Shows exact ST-level presence patterns and attempts chromosome/plasmid classification.
"""
import csv, collections, os

PROJDIR = "."
combined = f"{PROJDIR}/analyses/enterococcus_diversity_III/cell_wall_survey/combined_cell_wall_universe.tsv"
layer2 = f"{PROJDIR}/analyses/enterococcus_diversity_III/cell_wall_survey/all_cell_wall_cds.tsv"
HIFI_PROKKA = f"{PROJDIR}/analyses/enterococcus_diversity_III/prokka"
ISO_PROKKA  = f"{PROJDIR}/analyses/enterococcus_diversity_III/prokka_isolates"

# Known ST assignments
ST_MAP = {
    "1044E_novelST": "novelST", "1044N_ST789": "ST789",
    "1179C_ST18": "ST18",       "1179C_ST736": "ST736", "1179I_ST736": "ST736",
    "cp18": "ST18", "cp19": "ST18", "cp20": "ST18", "cp21": "ST18", "cp23": "ST18",
    "cp30": "ST736", "cp31": "ST736", "cp32": "ST736", "cp33": "ST736",
}
PATIENT_MAP = {
    "1044E_novelST": "1044", "1044N_ST789": "1044",
    "1179C_ST18": "1179",    "1179C_ST736": "1179",   "1179I_ST736": "1179",
    **{f"cp{n}": "cp_isolates" for n in [18,19,20,21,23,30,31,32,33]},
}
# Hifiasm MAGs have single chromosomal contig; cp isolates may have plasmid contigs
HIFI_LABELS = {"1044E_novelST","1044N_ST789","1179C_ST18","1179C_ST736","1179I_ST736"}

LABELS = ["1044E_novelST","1044N_ST789","1179C_ST18","1179C_ST736","1179I_ST736",
          "cp18","cp19","cp20","cp21","cp23","cp30","cp31","cp32","cp33"]

# -----------------------------------------------------------------------
# Build a map of locus_tag → contig for cp isolates (to infer chrom/plasmid)
# -----------------------------------------------------------------------
locus_contig = {}  # "label:locus" → "chrom" or "plasmid"
for label in [l for l in LABELS if l.startswith("cp")]:
    prokka_dir = f"{ISO_PROKKA}/{label}"
    gbk_path = f"{prokka_dir}/{label}.gbk"
    if not os.path.exists(gbk_path):
        continue
    # Parse GBK: identify LOCUS header (contig name) and CDS locus_tags
    current_contig = None
    contig_lengths = {}
    contig_for_tag = {}
    with open(gbk_path) as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                parts = line.split()
                current_contig = parts[1]
                try:
                    contig_lengths[current_contig] = int(parts[2])
                except ValueError:
                    pass
            if '/locus_tag="' in line:
                lt = line.strip().split('"')[1]
                contig_for_tag[lt] = current_contig
    # Identify chromosome = largest contig
    if contig_lengths:
        chrom_contig = max(contig_lengths, key=contig_lengths.get)
        for lt, contig in contig_for_tag.items():
            loc_type = "chrom" if contig == chrom_contig else "plasmid"
            locus_contig[f"{label}:{lt}"] = loc_type

# -----------------------------------------------------------------------
# Load layer2 and combined
# -----------------------------------------------------------------------
layer2_genes = set()
with open(layer2) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        layer2_genes.add(row["canonical"].lower().strip())

# Load COG-M or ko00550 eggNOG hits
pg_rows = []
with open(combined) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["source"] != "eggnog":
            continue
        if "M" not in row["cog"] and "ko00550" not in row["kegg_pathway"]:
            continue
        pg_rows.append(row)

# Group by preferred_name
by_name = collections.defaultdict(lambda: {"hits": [], "desc": ""})
for r in pg_rows:
    p = r["preferred_name"]
    by_name[p]["hits"].append(r)
    by_name[p]["desc"] = r["description"][:70]

# -----------------------------------------------------------------------
# Print detailed table for differential genes not in keyword sweep
# -----------------------------------------------------------------------
print("=== NOVEL DIFFERENTIAL COG-M/PG-KEGG GENES — exact genome presence ===\n")
for pname, d in sorted(by_name.items(), key=lambda x: len(x[1]["hits"])):
    hits = d["hits"]
    plow = pname.lower().strip()
    if not plow or plow == "-" or plow in layer2_genes:
        continue
    labels_present = sorted(set(h["label"] for h in hits))
    n = len(labels_present)
    if n == 0 or n == 14:
        continue

    # Classify by ST
    by_st = collections.defaultdict(list)
    for lbl in labels_present:
        st = ST_MAP.get(lbl, "?")
        by_st[st].append(lbl)

    # Infer location for cp isolates
    locs = set()
    for h in hits:
        key = f"{h['label']}:{h['locus']}"
        if key in locus_contig:
            locs.add(locus_contig[key])
    loc_str = "/".join(sorted(locs)) if locs else "chrom (hifiasm MAGs only)"

    print(f"Gene: {pname}  [{d['desc'][:60]}]")
    print(f"  Present in {n}/14 genomes | Location: {loc_str}")
    for st, lbls in sorted(by_st.items()):
        print(f"  {st}: {', '.join(lbls)}")
    print()

# -----------------------------------------------------------------------
# Also print the "universal but missed" table with location info
# -----------------------------------------------------------------------
print("\n=== UNIVERSAL (all 14) COG-M genes NOT in keyword sweep ===\n")
print(f"{'Gene':<18} {'Loc (cp isolates)':<30} Description")
print("-"*100)
for pname, d in sorted(by_name.items()):
    plow = pname.lower().strip()
    if not plow or plow == "-" or plow in layer2_genes:
        continue
    labels_present = set(h["label"] for h in d["hits"])
    if len(labels_present) < 14:
        continue
    # Check location in cp isolates
    locs = set()
    for h in d["hits"]:
        key = f"{h['label']}:{h['locus']}"
        if key in locus_contig:
            locs.add(locus_contig[key])
    loc_str = "/".join(sorted(locs)) if locs else "n/a"
    print(f"{pname:<18} {loc_str:<30} {d['desc'][:55]}")
