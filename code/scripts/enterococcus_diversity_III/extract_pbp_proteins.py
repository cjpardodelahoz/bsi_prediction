#!/usr/bin/env python3
"""
extract_pbp_proteins.py
Phase IV Prong 4c/4d — Extract target protein sequences from Prokka GBK files.

Extracts CDS sequences for:
  - Class A PBPs: ponA, pbpA, pbp1B, pbp2B, pbp2B2, pbp2A, pbp5
  - Cell wall synthesis: ddlB, murA, murB, murC, murD, murE, murF, murG, dacA, ftsW3, pbpB
  - Any additional gene in TARGET_GENES list

Writes:
  - Per-gene multiFASTA AA files (for BLASTp)
  - Summary TSV: genome × gene presence/absence + sequence length
  - genes_extracted.tsv: all extracted CDS with genome, locus_tag, gene, product, length, contig_size

Usage:
  python3 extract_pbp_proteins.py

Run locally after all prokka GBKs are available.
"""

from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import csv, sys

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJDIR = Path(__file__).resolve().parents[3]
HIFI_PROKKA = PROJDIR / "analyses/enterococcus_diversity_III/prokka"
ISO_PROKKA  = PROJDIR / "analyses/enterococcus_diversity_III/prokka_isolates"
OUTDIR      = PROJDIR / "analyses/enterococcus_diversity_III/class_a_pbp"
OUTDIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Genome manifest — hifiasm_meta primary only (no myloasm duplicates)
# Label format: sample_ST
# ---------------------------------------------------------------------------
HIFI_GENOMES = {
    "1044E__hifiasm_meta__s10_ctg000011c": {"label": "1044E_novelST",  "patient": "1044", "ST": "novel", "source": "hifiasm"},
    "1044N__hifiasm_meta__s3_ctg000004c":  {"label": "1044N_ST789",    "patient": "1044", "ST": "ST789",  "source": "hifiasm"},
    "1179C__hifiasm_meta__s0_ctg000001c":  {"label": "1179C_ST18",     "patient": "1179", "ST": "ST18",   "source": "hifiasm"},
    "1179C__hifiasm_meta__s1_ctg000002c":  {"label": "1179C_ST736",    "patient": "1179", "ST": "ST736",  "source": "hifiasm"},
    "1179I__hifiasm_meta__s1_ctg000002c":  {"label": "1179I_ST736",    "patient": "1179", "ST": "ST736",  "source": "hifiasm"},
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

# ---------------------------------------------------------------------------
# Target gene names (exact /gene= match, case-insensitive)
# ---------------------------------------------------------------------------
# Class A PBPs
CLASS_A_PBPS = {"pona", "pbpa", "pbp1b", "pbp2b", "pbp2b2", "pbp2a", "pbp5"}
# Cell wall synthesis
CELL_WALL_GENES = {"ddlb", "mura", "murb", "murc", "murd", "mure", "murf", "murg",
                   "daca", "ftsw3", "ftsw", "pbpb"}
# Additional PBP synonyms Prokka may use
PBP_SYNONYMS = {"pona2", "pbp1a", "pbp1", "pbp2", "pbp3", "pbp4", "pbp6", "pbpx",
                "ponA", "pbpA", "pbp1B", "pbp2B", "pbp2B2", "pbp2A"}

ALL_TARGETS = CLASS_A_PBPS | CELL_WALL_GENES | {s.lower() for s in PBP_SYNONYMS}

# ---------------------------------------------------------------------------
# Also match by product keyword (for genes that Prokka annotates by product only)
# ---------------------------------------------------------------------------
PRODUCT_KEYWORDS = [
    "penicillin-binding", "transpeptidase", "transglycosylase",
    "peptidoglycan glycosyltransferase", "d-ala-d-ala", "d-alanine--d-alanine",
    "murein", "cell wall", "ddl"
]

def matches_target(feature):
    """Return (gene_name, reason) or (None, None) if not a target."""
    gene = feature.qualifiers.get("gene", [""])[0].lower().strip()
    product = feature.qualifiers.get("product", [""])[0].lower()

    if gene in ALL_TARGETS:
        return feature.qualifiers.get("gene", [gene])[0], "gene_name"

    for kw in PRODUCT_KEYWORDS:
        if kw in product:
            return gene or "unknown", "product_keyword"

    return None, None

# ---------------------------------------------------------------------------
# Parse GBKs and collect sequences
# ---------------------------------------------------------------------------
# per_gene[gene_name][genome_label] = list of (locus_tag, aa_seq, contig_id, contig_size, product, source)
per_gene = {}
all_rows = []  # for genes_extracted.tsv

def process_gbk(gbk_path, meta):
    label    = meta["label"]
    patient  = meta["patient"]
    ST       = meta["ST"]
    source   = meta["source"]

    records = list(SeqIO.parse(str(gbk_path), "genbank"))
    print(f"  {label}: {len(records)} contigs, {gbk_path.name}")

    for rec in records:
        contig_id   = rec.id
        contig_size = len(rec.seq)
        # Classify contig type by size
        contig_type = "chromosome" if contig_size >= 2_000_000 else "plasmid"

        for feat in rec.features:
            if feat.type != "CDS":
                continue
            gene_name, reason = matches_target(feat)
            if gene_name is None:
                continue

            locus_tag = feat.qualifiers.get("locus_tag", ["?"])[0]
            product   = feat.qualifiers.get("product", ["?"])[0]
            aa_seq    = feat.qualifiers.get("translation", [None])[0]
            if aa_seq is None:
                continue

            canonical = gene_name.lower()
            if canonical not in per_gene:
                per_gene[canonical] = {}
            if label not in per_gene[canonical]:
                per_gene[canonical][label] = []

            per_gene[canonical][label].append({
                "locus_tag":   locus_tag,
                "aa_seq":      aa_seq,
                "contig_id":   contig_id,
                "contig_size": contig_size,
                "contig_type": contig_type,
                "product":     product,
                "source":      source,
                "ST":          ST,
                "patient":     patient,
                "reason":      reason,
            })

            all_rows.append({
                "genome":       label,
                "patient":      patient,
                "ST":           ST,
                "source":       source,
                "locus_tag":    locus_tag,
                "gene":         gene_name,
                "canonical":    canonical,
                "product":      product,
                "aa_len":       len(aa_seq),
                "contig_id":    contig_id,
                "contig_type":  contig_type,
                "contig_size":  contig_size,
                "reason":       reason,
            })

# --- Hifiasm genomes ---
print("=== Processing hifiasm chromosomes ===")
for dirname, meta in HIFI_GENOMES.items():
    gbk = HIFI_PROKKA / dirname / f"{dirname}.gbk"
    if not gbk.exists():
        print(f"  [WARN] Missing: {gbk}")
        continue
    process_gbk(gbk, meta)

# --- Plasmidsaurus isolates ---
print("=== Processing Plasmidsaurus isolates ===")
for iso, meta in ISOLATE_GENOMES.items():
    gbk = ISO_PROKKA / iso / f"{iso}.gbk"
    if not gbk.exists():
        print(f"  [WARN] Missing: {gbk}")
        continue
    process_gbk(gbk, meta)

# ---------------------------------------------------------------------------
# Write per-gene multiFASTA AA files
# ---------------------------------------------------------------------------
print("\n=== Writing per-gene FASTA files ===")
for gene, genomes in sorted(per_gene.items()):
    fasta_path = OUTDIR / f"{gene}.faa"
    records = []
    for label, hits in sorted(genomes.items()):
        for i, h in enumerate(hits):
            seq_id = f"{label}__{h['locus_tag']}__{h['contig_type']}"
            if len(hits) > 1:
                seq_id += f"__copy{i+1}"
            r = SeqRecord(
                seq=__import__("Bio.Seq", fromlist=["Seq"]).Seq(h["aa_seq"]),
                id=seq_id,
                description=f"ST={h['ST']} patient={h['patient']} product={h['product']}",
            )
            records.append(r)
    SeqIO.write(records, str(fasta_path), "fasta")
    print(f"  {gene}: {len(records)} sequences → {fasta_path.name}")

# ---------------------------------------------------------------------------
# Write genes_extracted.tsv (all extracted CDS)
# ---------------------------------------------------------------------------
tsv_path = OUTDIR / "genes_extracted.tsv"
if all_rows:
    fieldnames = list(all_rows[0].keys())
    with open(tsv_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(all_rows)
print(f"\n[OK] genes_extracted.tsv: {len(all_rows)} CDS records")

# ---------------------------------------------------------------------------
# Write presence/absence summary TSV
# ---------------------------------------------------------------------------
all_labels = list(HIFI_GENOMES[k]["label"] for k in HIFI_GENOMES) + \
             list(ISOLATE_GENOMES[k]["label"] for k in ISOLATE_GENOMES)

pa_path = OUTDIR / "pbp_presence_absence.tsv"
with open(pa_path, "w", newline="") as fh:
    writer = csv.writer(fh, delimiter="\t")
    writer.writerow(["gene"] + all_labels)
    for gene in sorted(per_gene.keys()):
        row = [gene]
        for label in all_labels:
            copies = per_gene[gene].get(label, [])
            if not copies:
                row.append("absent")
            elif len(copies) == 1:
                row.append(f"1 ({copies[0]['contig_type']})")
            else:
                row.append(f"{len(copies)}x ({','.join(c['contig_type'] for c in copies)})")
        writer.writerow(row)
print(f"[OK] pbp_presence_absence.tsv written")

print("\n[DONE] extract_pbp_proteins.py complete")
print(f"       Genes found: {sorted(per_gene.keys())}")
print(f"       Output dir:  {OUTDIR}")
