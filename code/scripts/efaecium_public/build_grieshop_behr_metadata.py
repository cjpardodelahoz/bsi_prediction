#!/usr/bin/env python3
"""Build base metadata for the Grieshop/Behr et al. (Nature) genome collection.

These are locally-provided FASTA assemblies (no NCBI accessions, no metadata
table) of bloodstream-infection Enterococcus isolates collected at Stanford
Hospital, 2020-2023. Some isolates are not E. faecium (species is inferred
downstream from auto-scheme MLST, see mlst_efaecium_pub.sh).

This script computes per-genome contig statistics directly from the FASTA
files and classifies assembly status/contiguity:
  - assembly_status = "complete" if the largest contig is within the
    expected size range for a closed Enterococcus chromosome (>= 2.0 Mb),
    otherwise "draft" (fragmented, no chromosome-sized contig resolved).
  - assembly_contiguity = "circular chromosome (single contig)" when exactly
    one contig exceeds the chromosome-size threshold, "chromosome + N small
    contigs (likely plasmids)" when additional small contigs are present,
    or "fragmented / no closed chromosome" otherwise.

Note: FASTA headers here only carry a coverage tag (e.g. "coverage=99.7x"),
with no explicit circular=true/false flag, so contiguity is inferred from
contig count/size rather than an assembler-reported flag.

Input:  data/efaecium_public_genomes/grieshop_behr_et_al_nature/*.fna
Output: analyses/efaecium_public/grieshop_behr/genome_metadata.csv
"""
import os
import re
import glob
import csv

PROJECT = "/Users/pardodc/projects/bsi_prediction"
FASTA_DIR = os.path.join(PROJECT, "data/efaecium_public_genomes/grieshop_behr_et_al_nature")
OUT_DIR = os.path.join(PROJECT, "analyses/efaecium_public/grieshop_behr")
CHROMOSOME_MIN_BP = 2_000_000

os.makedirs(OUT_DIR, exist_ok=True)

# Filenames of the form TW8STJ_<n>_<well>_Ente_<species>.fna carry an explicit
# species label; everything else (EF*, EF_B*, FM*, FM_B*) has no species hint
# in the filename and is resolved later via auto-scheme MLST.
species_map = {
    "avium": "Enterococcus avium",
    "casseliflavus": "Enterococcus casseliflavus",
    "gallinarum": "Enterococcus gallinarum",
    "durans-hirae": "Enterococcus durans/hirae",
    "raffinosus": "Enterococcus raffinosus",
}


def parse_fasta_contigs(path):
    lengths = []
    seqlen = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if seqlen:
                    lengths.append(seqlen)
                seqlen = 0
            else:
                seqlen += len(line.strip())
    if seqlen:
        lengths.append(seqlen)
    return lengths


rows = []
for fpath in sorted(glob.glob(os.path.join(FASTA_DIR, "*.fna"))):
    sample_id = os.path.splitext(os.path.basename(fpath))[0]
    lengths = parse_fasta_contigs(fpath)
    lengths.sort(reverse=True)
    num_contigs = len(lengths)
    total_length = sum(lengths)
    max_contig = lengths[0] if lengths else 0

    species_hint = None
    m = re.search(r"Ente_([A-Za-z-]+)$", sample_id)
    if m:
        species_hint = species_map.get(m.group(1), f"Enterococcus {m.group(1)}")

    n_chromosome_sized = sum(1 for l in lengths if l >= CHROMOSOME_MIN_BP)
    if n_chromosome_sized == 1:
        assembly_status = "complete"
        if num_contigs == 1:
            contiguity = "circular chromosome (single contig)"
        else:
            contiguity = f"chromosome + {num_contigs - 1} small contig(s) (likely plasmids)"
    elif n_chromosome_sized > 1:
        assembly_status = "draft"
        contiguity = f"{n_chromosome_sized} chromosome-sized contigs (unresolved/mis-assembled)"
    else:
        assembly_status = "draft"
        contiguity = "fragmented / no closed chromosome"

    rows.append({
        "accession": sample_id,
        "source_collection": "grieshop_behr_et_al_nature",
        "species": species_hint or "",
        "st": "",
        "collection_year": "2020-2023",
        "country": "USA",
        "sample_source": "blood",
        "assembly_status": assembly_status,
        "assembly_contiguity": contiguity,
        "num_contigs": num_contigs,
        "total_length": total_length,
        "max_contig_length": max_contig,
    })

out_csv = os.path.join(OUT_DIR, "genome_metadata.csv")
with open(out_csv, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    writer.writeheader()
    writer.writerows(rows)

n_complete = sum(1 for r in rows if r["assembly_status"] == "complete")
print(f"Parsed {len(rows)} Grieshop/Behr genomes")
print(f"  complete (closed chromosome): {n_complete}")
print(f"  draft/fragmented: {len(rows) - n_complete}")
print(f"  with filename species hint: {sum(1 for r in rows if r['species'])}")
print(f"Wrote {out_csv}")
