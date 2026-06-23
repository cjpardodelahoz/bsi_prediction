#!/usr/bin/env python3
"""
merge_cell_wall_hits.py
Phase IV Prong 4d Layer 3c — Merge eggNOG and HMMER cell wall hits.

Combines:
  1. eggNOG-mapper annotations filtered for COG-M (cell wall/membrane), COG-T (signal transduction),
     and KEGG pathways ko00550 (peptidoglycan biosynthesis), ko02020 (two-component system)
  2. HMMER hits from unannotated proteins (cell wall Pfam profiles)
  3. Cross-references with keyword sweep (cell_wall_keyword_sweep.py output)

Produces:
  - combined_cell_wall_universe.tsv: all candidate genes from all three layers
  - layer3_new_candidates.tsv: genes found ONLY in layer 3 (not in keyword sweep)
  - per-gene FASTAs for any new candidates (for downstream BLASTp)

Usage: python3 merge_cell_wall_hits.py
"""

from pathlib import Path
import csv, collections

PROJDIR = Path(__file__).resolve().parents[3]
EGGNOG_DIR  = PROJDIR / "analyses/enterococcus_diversity_III/eggnog"
SURVEY_DIR  = PROJDIR / "analyses/enterococcus_diversity_III/cell_wall_survey"
HMMER_DIR   = SURVEY_DIR / "hmmer_results"
ISO_PROKKA  = PROJDIR / "analyses/enterococcus_diversity_III/prokka_isolates"
HIFI_PROKKA = PROJDIR / "analyses/enterococcus_diversity_III/prokka"
OUTDIR      = SURVEY_DIR
FASTA_DIR   = SURVEY_DIR / "per_gene_faa"

# COG categories of interest
COG_KEEP = {"M", "T"}  # M=cell wall/membrane, T=signal transduction

# KEGG pathways of interest
KEGG_KEEP = {"ko00550", "ko02020"}  # peptidoglycan biosynthesis, two-component system

# -----------------------------------------------------------------------
# Genome manifest
# -----------------------------------------------------------------------
LABELS = [
    "1044E_novelST", "1044N_ST789",
    "1179C_ST18", "1179C_ST736", "1179I_ST736",
    "cp18", "cp19", "cp20", "cp21", "cp23",
    "cp30", "cp31", "cp32", "cp33",
]

# -----------------------------------------------------------------------
# 1. Load keyword sweep results (Layer 2 canonical genes)
# -----------------------------------------------------------------------
layer2_genes = set()
keyword_cds_file = SURVEY_DIR / "all_cell_wall_cds.tsv"
if keyword_cds_file.exists():
    with open(keyword_cds_file) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            layer2_genes.add(row["canonical"])
print(f"[INFO] Layer 2 keyword sweep: {len(layer2_genes)} canonical gene entries")

# -----------------------------------------------------------------------
# 2. Parse eggNOG annotations → collect COG-M/T and KEGG pathway hits
# -----------------------------------------------------------------------
# eggNOG annotation column order (v2.1.x):
# 0:query 1:seed_ortholog 2:evalue 3:score 4:eggNOG_OGs 5:max_annot_lvl
# 6:COG_category 7:Description 8:Preferred_name 9:GOs 10:EC 11:KEGG_ko
# 12:KEGG_Pathway 13:KEGG_Module 14:KEGG_Reaction 15:KEGG_rclass
# 16:BRITE 17:KEGG_TC 18:CAZy 19:BiGG_Reaction 20:PFAMs

eggnog_hits = {}  # locus_tag → {label, COG, KEGG_pathway, preferred_name, description}

for label in LABELS:
    annot_file = EGGNOG_DIR / label / f"{label}.emapper.annotations"
    if not annot_file.exists():
        print(f"  [WARN] Missing eggNOG output for {label}")
        continue
    n_added = 0
    with open(annot_file) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 13:
                continue
            locus     = parts[0]
            cog_cat   = parts[6] if len(parts) > 6 else ""
            desc      = parts[7] if len(parts) > 7 else ""
            pref_name = parts[8] if len(parts) > 8 else ""
            kegg_ko   = parts[11] if len(parts) > 11 else ""
            kegg_path = parts[12] if len(parts) > 12 else ""

            # Check COG category
            relevant_cog = any(c in cog_cat for c in COG_KEEP)
            # Check KEGG pathway
            relevant_kegg = any(k in kegg_path for k in KEGG_KEEP)

            if relevant_cog or relevant_kegg:
                key = f"{label}:{locus}"
                eggnog_hits[key] = {
                    "label": label, "locus": locus,
                    "cog": cog_cat, "kegg_pathway": kegg_path,
                    "kegg_ko": kegg_ko, "preferred_name": pref_name,
                    "description": desc, "source": "eggnog",
                }
                n_added += 1
    print(f"  {label}: {n_added} COG-M/T or KEGG ko00550/ko02020 hits")

print(f"[INFO] Total eggNOG cell wall hits: {len(eggnog_hits)}")

# -----------------------------------------------------------------------
# 3. Parse HMMER results (Layer 3b — unannotated proteins only)
# -----------------------------------------------------------------------
hmmer_hits = {}

for label in LABELS:
    hmmer_file = HMMER_DIR / f"{label}_hmmer.tsv"
    if not hmmer_file.exists():
        continue
    n_added = 0
    with open(hmmer_file) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 7:
                continue
            hmm_name    = parts[0]   # HMM profile name (target in hmmscan domtblout)
            target_name = parts[3]   # query protein (locus_tag)
            evalue      = parts[6]
            try:
                if float(evalue) > 1e-5:
                    continue
            except ValueError:
                continue
            key = f"{label}:{target_name}"
            if key not in hmmer_hits:
                hmmer_hits[key] = {
                    "label": label, "locus": target_name,
                    "pfam": hmm_name, "evalue": evalue,
                    "source": "hmmer_pfam",
                }
                n_added += 1
    if n_added:
        print(f"  {label}: {n_added} new HMMER cell wall hits")

print(f"[INFO] Total HMMER new hits: {len(hmmer_hits)}")

# -----------------------------------------------------------------------
# 4. Write combined_cell_wall_universe.tsv
# -----------------------------------------------------------------------
all_hits = list(eggnog_hits.values()) + list(hmmer_hits.values())

combined_path = OUTDIR / "combined_cell_wall_universe.tsv"
if all_hits:
    fieldnames = ["label", "locus", "source", "cog", "kegg_pathway", "kegg_ko",
                  "preferred_name", "description", "pfam", "evalue"]
    with open(combined_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(all_hits)
    print(f"\n[OK] combined_cell_wall_universe.tsv: {len(all_hits)} total hits")

# -----------------------------------------------------------------------
# 5. Identify genuinely new candidates (in Layer 3 but not Layer 2)
# -----------------------------------------------------------------------
# For this we need to map locus_tag → canonical gene name via GBK lookup
# (simplified: just flag hits where preferred_name/pfam not in layer2_genes)
new_candidates = []
for hit in all_hits:
    pname = hit.get("preferred_name", "").lower().strip()
    if pname and pname not in layer2_genes and pname != "-":
        new_candidates.append(hit)
    elif not pname and hit.get("source") == "hmmer_pfam":
        new_candidates.append(hit)

new_path = OUTDIR / "layer3_new_candidates.tsv"
if new_candidates:
    fieldnames = list(new_candidates[0].keys())
    with open(new_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(new_candidates)
    print(f"[OK] layer3_new_candidates.tsv: {len(new_candidates)} proteins not in keyword sweep")
else:
    print("[OK] No new candidates beyond keyword sweep — Layer 2 is comprehensive")
    Path(new_path).write_text("No new candidates found beyond keyword sweep\n")

print("\n[DONE] merge_cell_wall_hits.py complete")
print(f"       Output: {OUTDIR}")
