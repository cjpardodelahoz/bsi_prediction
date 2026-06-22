#!/usr/bin/env python3
"""
cell_wall_keyword_sweep.py
Phase IV Prong 4d Layer 2 — Exhaustive keyword sweep across all annotated CDS.

Searches all 18 GBKs for any gene potentially related to cell wall synthesis,
cell division, or beta-lactam resistance regulation. Reports:
  - Gene × genome presence/absence matrix
  - Any copy number variation
  - AA sequences written as FASTA (per gene) for downstream BLASTp comparison

Genes matching criteria but NOT in the targeted list (extract_pbp_proteins.py)
are the main discovery target here.

Output: analyses/enterococcus_diversity_III/cell_wall_survey/
"""

from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import csv, re, collections

PROJDIR = Path(__file__).resolve().parents[3]
HIFI_PROKKA = PROJDIR / "analyses/enterococcus_diversity_III/prokka"
ISO_PROKKA  = PROJDIR / "analyses/enterococcus_diversity_III/prokka_isolates"
OUTDIR      = PROJDIR / "analyses/enterococcus_diversity_III/cell_wall_survey"
OUTDIR.mkdir(parents=True, exist_ok=True)
FASTA_DIR = OUTDIR / "per_gene_faa"
FASTA_DIR.mkdir(exist_ok=True)

# -----------------------------------------------------------------------
# Genome manifest — all 14 representative genomes
# -----------------------------------------------------------------------
HIFI_GENOMES = {
    "1044E__hifiasm_meta__s10_ctg000011c": {"label": "1044E_novelST", "patient": "1044", "ST": "novel",  "source": "hifiasm"},
    "1044N__hifiasm_meta__s3_ctg000004c":  {"label": "1044N_ST789",   "patient": "1044", "ST": "ST789",  "source": "hifiasm"},
    "1179C__hifiasm_meta__s0_ctg000001c":  {"label": "1179C_ST18",    "patient": "1179", "ST": "ST18",   "source": "hifiasm"},
    "1179C__hifiasm_meta__s1_ctg000002c":  {"label": "1179C_ST736",   "patient": "1179", "ST": "ST736",  "source": "hifiasm"},
    "1179I__hifiasm_meta__s1_ctg000002c":  {"label": "1179I_ST736",   "patient": "1179", "ST": "ST736",  "source": "hifiasm"},
}
ISOLATE_GENOMES = {
    "cp18": {"label": "cp18", "patient": "1179", "ST": "ST18",  "source": "plasmidsaurus"},
    "cp19": {"label": "cp19", "patient": "1179", "ST": "ST18",  "source": "plasmidsaurus"},
    "cp20": {"label": "cp20", "patient": "1179", "ST": "ST18",  "source": "plasmidsaurus"},
    "cp21": {"label": "cp21", "patient": "1179", "ST": "ST18",  "source": "plasmidsaurus"},
    "cp23": {"label": "cp23", "patient": "1179", "ST": "ST18",  "source": "plasmidsaurus"},
    "cp30": {"label": "cp30", "patient": "1179", "ST": "ST736", "source": "plasmidsaurus"},
    "cp31": {"label": "cp31", "patient": "1179", "ST": "ST736", "source": "plasmidsaurus"},
    "cp32": {"label": "cp32", "patient": "1179", "ST": "ST736", "source": "plasmidsaurus"},
    "cp33": {"label": "cp33", "patient": "1179", "ST": "ST736", "source": "plasmidsaurus"},
}

ALL_GENOMES = {}
ALL_GENOMES.update({k: v for k, v in HIFI_GENOMES.items()})
ALL_GENOMES.update({k: v for k, v in ISOLATE_GENOMES.items()})
ALL_LABELS = [v["label"] for v in ALL_GENOMES.values()]

# -----------------------------------------------------------------------
# Keyword sets — compiled as regex for speed
# -----------------------------------------------------------------------
KEYWORD_PATTERNS = [
    # Biosynthesis
    r"cell wall", r"peptidoglycan", r"murein", r"transpeptidase", r"transglycosylase",
    r"d-alanine", r"d-ala", r"undecaprenyl", r"lipid ii", r"n-acetylmuramic",
    r"n-acetylglucosamine", r"glucosamine-1-phosphate", r"mur[a-z]",
    # PBPs and beta-lactam
    r"penicillin.binding", r"\bpbp\b", r"beta.lactam", r"beta-lactam",
    # Cell division
    r"cell division", r"ftsz\b", r"ftsw\b", r"ftsa\b", r"ftsq\b", r"ftsi\b",
    r"septal", r"divisome", r"septum",
    # Two-component regulators
    r"walr\b", r"walk\b", r"liar\b", r"lias\b", r"liaf\b",
    r"yycf\b", r"yycg\b", r"vrar\b", r"vras\b", r"grar\b", r"gras\b",
    r"vanr\b", r"vans\b",
    # Cell wall modification / resistance effectors
    r"d-alanylation", r"dlt[a-z]?\b", r"mprf\b",
    r"lysylphosphatidylglycerol", r"teichoic acid",
    r"pgdA\b", r"ddl\b", r"pbpa\b", r"pona\b",
    # Peptidoglycan recycling/hydrolysis
    r"n-acetylmuramidase", r"muramidase", r"amidase", r"endopeptidase",
    r"dd-carboxy", r"ld-transpeptidase", r"ld-carboxypeptidase",
]

COMPILED = [re.compile(p, re.IGNORECASE) for p in KEYWORD_PATTERNS]

def matches_keyword(text):
    for pat in COMPILED:
        if pat.search(text):
            return True
    return False

# -----------------------------------------------------------------------
# Process all GBKs
# -----------------------------------------------------------------------
# per_gene[canonical_gene][genome_label] = list of hit dicts
per_gene = collections.defaultdict(lambda: collections.defaultdict(list))
all_rows = []

def canonical_gene_key(gene, product):
    """Canonical key: prefer gene name; fall back to cleaned product."""
    if gene and gene != "?" and gene.lower() != "unknown":
        return gene.lower().strip()
    # Use first 40 chars of product as key
    return f"product:{product[:40].lower().strip()}"

def process_gbk(gbk_path, meta):
    label   = meta["label"]
    ST      = meta["ST"]
    patient = meta["patient"]
    source  = meta["source"]

    records = list(SeqIO.parse(str(gbk_path), "genbank"))
    hit_count = 0

    for rec in records:
        contig_size = len(rec.seq)
        contig_type = "chromosome" if contig_size >= 2_000_000 else "plasmid"

        for feat in rec.features:
            if feat.type != "CDS":
                continue
            gene    = feat.qualifiers.get("gene",    ["?"])[0]
            product = feat.qualifiers.get("product", ["?"])[0]
            aa_seq  = feat.qualifiers.get("translation", [None])[0]
            locus   = feat.qualifiers.get("locus_tag", ["?"])[0]

            if aa_seq is None:
                continue

            # Check gene name OR product description
            if not (matches_keyword(gene) or matches_keyword(product)):
                continue

            key = canonical_gene_key(gene, product)
            per_gene[key][label].append({
                "locus_tag":   locus,
                "gene":        gene,
                "product":     product,
                "aa_seq":      aa_seq,
                "contig_type": contig_type,
                "contig_size": contig_size,
                "ST":          ST,
                "patient":     patient,
                "source":      source,
            })
            all_rows.append({
                "genome":       label,
                "patient":      patient,
                "ST":           ST,
                "source":       source,
                "locus_tag":    locus,
                "gene":         gene,
                "canonical":    key,
                "product":      product,
                "aa_len":       len(aa_seq),
                "contig_type":  contig_type,
                "contig_size":  contig_size,
            })
            hit_count += 1

    print(f"  {label}: {hit_count} cell wall CDS hits across {len(records)} contigs")

# --- Run ---
print("=== Processing hifiasm chromosomes ===")
for dirname, meta in HIFI_GENOMES.items():
    gbk = HIFI_PROKKA / dirname / f"{dirname}.gbk"
    if not gbk.exists():
        print(f"  [WARN] Missing: {gbk}")
        continue
    process_gbk(gbk, meta)

print("=== Processing Plasmidsaurus isolates ===")
for iso, meta in ISOLATE_GENOMES.items():
    gbk = ISO_PROKKA / iso / f"{iso}.gbk"
    if not gbk.exists():
        print(f"  [WARN] Missing: {gbk}")
        continue
    process_gbk(gbk, meta)

# -----------------------------------------------------------------------
# Write per-gene multiFASTA files (for downstream BLASTp)
# -----------------------------------------------------------------------
print("\n=== Writing per-gene FASTA files ===")
for key, genomes in sorted(per_gene.items()):
    # Sanitize key for filename
    safe_key = re.sub(r'[^A-Za-z0-9_\-]', '_', key)[:60]
    fasta_path = FASTA_DIR / f"{safe_key}.faa"
    records = []
    for label, hits in sorted(genomes.items()):
        for i, h in enumerate(hits):
            sid = f"{label}__{h['locus_tag']}__{h['contig_type']}"
            if len(hits) > 1:
                sid += f"__copy{i+1}"
            records.append(SeqRecord(
                Seq(h["aa_seq"]), id=sid,
                description=f"ST={h['ST']} {h['product'][:60]}",
            ))
    SeqIO.write(records, str(fasta_path), "fasta")

print(f"  {len(per_gene)} unique gene entries → FASTA files in {FASTA_DIR}")

# -----------------------------------------------------------------------
# Write all_cell_wall_cds.tsv
# -----------------------------------------------------------------------
cds_path = OUTDIR / "all_cell_wall_cds.tsv"
if all_rows:
    with open(cds_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(all_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(all_rows)
print(f"[OK] all_cell_wall_cds.tsv: {len(all_rows)} CDS records")

# -----------------------------------------------------------------------
# Write presence/absence matrix
# -----------------------------------------------------------------------
pa_path = OUTDIR / "cell_wall_presence_absence.tsv"
with open(pa_path, "w", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    header = ["canonical_gene", "n_genomes_present", "note"] + ALL_LABELS
    writer.writerow(header)

    # Sort: genes absent in ≥1 genome first, then alphabetical
    def sort_key(k):
        n_present = sum(1 for lbl in ALL_LABELS if per_gene[k].get(lbl))
        n_total = len(ALL_LABELS)
        return (n_present == n_total, k)

    for key in sorted(per_gene.keys(), key=sort_key):
        genomes = per_gene[key]
        n_present = sum(1 for lbl in ALL_LABELS if genomes.get(lbl))

        # Check if any genome has multiple copies
        max_copies = max((len(genomes.get(lbl, [])) for lbl in ALL_LABELS), default=0)
        note = "copy_variation" if max_copies > 1 else ("absent_in_some" if n_present < len(ALL_LABELS) else "")

        row = [key, str(n_present), note]
        for lbl in ALL_LABELS:
            hits = genomes.get(lbl, [])
            if not hits:
                row.append("absent")
            elif len(hits) == 1:
                row.append(f"1_{hits[0]['contig_type']}")
            else:
                types = ",".join(h["contig_type"] for h in hits)
                row.append(f"{len(hits)}x_{types}")
        writer.writerow(row)

print(f"[OK] cell_wall_presence_absence.tsv: {len(per_gene)} genes × {len(ALL_LABELS)} genomes")

# -----------------------------------------------------------------------
# Flag genes with any absence or copy variation
# -----------------------------------------------------------------------
flagged = []
for key, genomes in per_gene.items():
    n_present = sum(1 for lbl in ALL_LABELS if genomes.get(lbl))
    max_copies = max((len(genomes.get(lbl, [])) for lbl in ALL_LABELS), default=0)
    if n_present < len(ALL_LABELS):
        absent_in = [lbl for lbl in ALL_LABELS if not genomes.get(lbl)]
        flagged.append(f"ABSENT_IN_SOME: {key} — absent in: {', '.join(absent_in)}")
    if max_copies > 1:
        multi = {lbl: len(genomes[lbl]) for lbl in ALL_LABELS if len(genomes.get(lbl, [])) > 1}
        flagged.append(f"COPY_VARIATION: {key} — multi-copy in: {multi}")

print(f"\n=== Flagged genes ({len(flagged)}) ===")
for f in flagged:
    print(f"  {f}")

flag_path = OUTDIR / "flagged_genes.txt"
flag_path.write_text("\n".join(flagged) + "\n")

print(f"\n[DONE] cell_wall_keyword_sweep.py complete")
print(f"       Total unique cell wall gene entries: {len(per_gene)}")
print(f"       Output dir: {OUTDIR}")
