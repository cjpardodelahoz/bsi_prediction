#!/usr/bin/env python3
"""
extract_pbp5_neighborhood_public.py
Extract the ±5 gene pbp5 neighborhood from all Prokka-annotated public
E. faecium genomes in analyses/efaecium_public/prokka/,
enriched with ISEScan IS element annotations.

Mirrors the logic of extract_pbp5_neighborhood.py.

Run on HPC (large Prokka/ISEScan outputs stay there):
  conda activate biopython
  python3 code/scripts/efaecium_public/extract_pbp5_neighborhood_public.py

Inputs:
  analyses/efaecium_public/prokka/{acc}/{acc}.gbk
  analyses/efaecium_public/isescan/{acc}/      (ISEScan output dir)
  analyses/efaecium_public/mlst/efaecium_mlst.tsv  (for ST annotation)

Output:
  analyses/efaecium_public/pbp5_neighborhood/neighborhood.tsv
"""

import os
from pathlib import Path
from Bio import SeqIO
import csv
import re

# ── Config ────────────────────────────────────────────────────────────────────
# Support running on HPC or locally
_default = '/data1/xavierj/carlos/bsi_prediction'
PROJECT_ROOT = Path(os.environ.get('BSI_PROJECT', _default))
ANA_ROOT    = PROJECT_ROOT / 'analyses/efaecium_public'
PROKKA_DIR  = ANA_ROOT / 'prokka'
ISESCAN_DIR = ANA_ROOT / 'isescan'
MLST_TSV    = ANA_ROOT / 'mlst/efaecium_mlst.tsv'
OUT_DIR     = ANA_ROOT / 'pbp5_neighborhood'
OUT_DIR.mkdir(parents=True, exist_ok=True)

WINDOW = 5


# ── Helpers (same as extract_pbp5_neighborhood.py) ─────────────────────────────

def load_mlst(mlst_tsv):
    """
    Parse mlst TSV (tab-separated, no header; columns: file, scheme, ST, alleles...)
    Returns dict: {basename → ST string} e.g. {'GCF_000583745.1': 'ST17'}
    """
    st_map = {}
    if not Path(mlst_tsv).exists():
        return st_map
    with open(mlst_tsv) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 3:
                continue
            fpath = parts[0]
            st    = parts[2]  # e.g. '17', '-' (unknown), or 'Novel'
            acc   = Path(fpath).stem  # strip .fna
            st_label = f'ST{st}' if st.isdigit() else st
            st_map[acc] = st_label
    return st_map


def load_isescan(isescan_acc_dir):
    """
    Load all IS elements for an accession directory.
    ISEScan produces one TSV per input FASTA (all contigs together):
      {isescan_acc_dir}/{acc}/{acc}.fna.tsv
    Returns list of IS element dicts (all contigs).
    """
    matches = list(Path(isescan_acc_dir).glob('**/*.fna.tsv'))
    if not matches:
        return []
    rows = []
    with open(matches[0]) as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for row in rd:
            rows.append(row)
    return rows


def is_overlapping(feat, is_rows, seqid):
    for row in is_rows:
        if row.get('seqID', '') != seqid:
            continue
        try:
            is_start = int(row['isBegin']) - 1
            is_end   = int(row['isEnd'])
        except (KeyError, ValueError):
            continue
        f_start = int(feat.location.start)
        f_end   = int(feat.location.end)
        if f_start < is_end and f_end > is_start:
            return row.get('family', ''), row.get('type', ''), row.get('cluster', '')
    return '', '', ''


def find_pbp5(cds_list):
    for i, feat in enumerate(cds_list):
        if feat.qualifiers.get('gene', [''])[0].lower() == 'pbp5':
            return i
    for i, feat in enumerate(cds_list):
        product = feat.qualifiers.get('product', [''])[0].lower()
        if 'penicillin binding protein 2' in product:
            return i
    return None


def normalize_coords(feat, pbp5_feat):
    pbp5_strand = int(pbp5_feat.location.strand)
    f_start  = int(feat.location.start)
    f_end    = int(feat.location.end)
    f_strand = int(feat.location.strand) if feat.location.strand is not None else 1
    if pbp5_strand == -1:
        pbp5_tss = int(pbp5_feat.location.end)
        return pbp5_tss - f_end, pbp5_tss - f_start, -f_strand
    else:
        pbp5_tss = int(pbp5_feat.location.start)
        return f_start - pbp5_tss, f_end - pbp5_tss, f_strand


# ── Main ──────────────────────────────────────────────────────────────────────
FIELDNAMES = [
    'genome_id', 'acc', 'st', 'contig', 'rank',
    'gene', 'product', 'is_transposase',
    'is_family', 'is_complete', 'is_cluster',
    'genomic_start', 'genomic_end', 'strand',
    'plot_start', 'plot_end', 'plot_dir',
    'length_aa',
]

# Build genome list dynamically from prokka output dir
gbk_paths = sorted(PROKKA_DIR.glob('*/*.gbk'))
if not gbk_paths:
    raise SystemExit(f'[ERROR] No GBK files found under {PROKKA_DIR} — '
                     'ensure prokka_efaecium_pub.sh has completed and been rsynced')

print(f'[INFO] Found {len(gbk_paths)} Prokka GBKs under {PROKKA_DIR}')

st_map = load_mlst(MLST_TSV)
print(f'[INFO] Loaded ST for {len(st_map)} accessions from {MLST_TSV}')

rows_out  = []
processed = 0
no_pbp5   = 0

for gbk_path in gbk_paths:
    acc         = gbk_path.stem   # e.g. GCF_000583745.1
    ise_acc_dir = ISESCAN_DIR / acc
    st          = st_map.get(acc, 'unknown')

    # Each GBK may contain multiple contigs (for scaffold-level assemblies)
    try:
        records = list(SeqIO.parse(str(gbk_path), 'genbank'))
    except Exception as e:
        print(f'  [WARN] Could not parse {gbk_path}: {e}')
        continue

    found_pbp5_in_acc = False

    for record in records:
        contig = record.id

        is_rows = load_isescan(ise_acc_dir) if ise_acc_dir.exists() else []

        cds_feats = sorted(
            [f for f in record.features if f.type == 'CDS'],
            key=lambda f: int(f.location.start)
        )

        pbp5_idx = find_pbp5(cds_feats)
        if pbp5_idx is None:
            continue

        found_pbp5_in_acc = True
        pbp5_feat = cds_feats[pbp5_idx]
        genome_id = f'{acc}__{contig}'

        win_start    = max(0, pbp5_idx - WINDOW)
        win_end      = min(len(cds_feats) - 1, pbp5_idx + WINDOW)
        window_feats = cds_feats[win_start : win_end + 1]

        for rank_abs, feat in enumerate(window_feats):
            rank = rank_abs - (pbp5_idx - win_start)

            gene    = feat.qualifiers.get('gene',    [''])[0]
            product = feat.qualifiers.get('product', ['hypothetical protein'])[0]
            aa_seq  = feat.qualifiers.get('translation', [''])[0]

            is_family, is_type, is_cluster = is_overlapping(feat, is_rows, contig)

            is_transposase = 1 if (
                is_family or
                'transposase' in gene.lower() or
                'transposase' in product.lower() or
                re.search(r'\bIS[0-9A-Za-z]', gene) or
                re.search(r'\bIS[0-9A-Za-z]', product)
            ) else 0

            plot_start, plot_end, plot_dir = normalize_coords(feat, pbp5_feat)

            rows_out.append({
                'genome_id':      genome_id,
                'acc':            acc,
                'st':             st,
                'contig':         contig,
                'rank':           rank,
                'gene':           gene,
                'product':        product,
                'is_transposase': is_transposase,
                'is_family':      is_family,
                'is_complete':    is_type,
                'is_cluster':     is_cluster,
                'genomic_start':  int(feat.location.start),
                'genomic_end':    int(feat.location.end),
                'strand':         int(feat.location.strand) if feat.location.strand else 1,
                'plot_start':     plot_start,
                'plot_end':       plot_end,
                'plot_dir':       plot_dir,
                'length_aa':      len(aa_seq),
            })
        processed += 1

    if not found_pbp5_in_acc:
        no_pbp5 += 1

print(f'[INFO] Processed {processed} contig(s) with pbp5 '
      f'({no_pbp5} accessions with no pbp5)')

# ── Write output ──────────────────────────────────────────────────────────────
out_path = OUT_DIR / 'neighborhood.tsv'
with open(out_path, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=FIELDNAMES, delimiter='\t')
    wr.writeheader()
    wr.writerows(rows_out)

print(f'[INFO] Wrote {len(rows_out)} rows → {out_path}')
