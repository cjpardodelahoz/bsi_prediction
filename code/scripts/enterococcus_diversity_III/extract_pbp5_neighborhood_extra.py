#!/usr/bin/env python3
"""
extract_pbp5_neighborhood_extra.py
Extract the ±5 gene pbp5 neighborhood from non-circular pbp5-containing
contigs annotated by prokka_pbp5_extra_contigs.sh and ISEScan
(isescan_pbp5_extra_contigs.sh).

Uses the same logic as extract_pbp5_neighborhood.py.  Outputs a TSV with
the same schema so it can be fed directly to plot_pbp5_extra_contigs.R
alongside the circular genome neighborhood for within-sample comparison.

Inputs (rsynced from HPC):
  analyses/enterococcus_diversity_III/non_circular_pbp5/prokka/{tag}/{tag}.gbk
  analyses/enterococcus_diversity_III/non_circular_pbp5/isescan/{tag}/

Output:
  analyses/enterococcus_diversity_III/non_circular_pbp5/pbp5_neighborhood_extra.tsv

Run locally after rsyncing HPC outputs:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/extract_pbp5_neighborhood_extra.py
"""

from pathlib import Path
from Bio import SeqIO
import csv
import re

# ── Config ────────────────────────────────────────────────────────────────────
LOCAL_ROOT = Path('/Users/pardodc/projects/bsi_prediction')
ANA_ROOT   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III'
NCP_ROOT   = ANA_ROOT / 'non_circular_pbp5'
PROKKA_DIR = NCP_ROOT / 'prokka'
ISESCAN_DIR = NCP_ROOT / 'isescan'

WINDOW = 5  # CDS features upstream and downstream of pbp5

MANIFEST = [
    {'sample': '1044E', 'assembler': 'hifiasm_meta'},
    {'sample': '1044E', 'assembler': 'myloasm'},
    {'sample': '1044N', 'assembler': 'hifiasm_meta'},
    {'sample': '1044N', 'assembler': 'myloasm'},
    {'sample': '1179C', 'assembler': 'hifiasm_meta'},
    {'sample': '1179C', 'assembler': 'myloasm'},
    {'sample': '1179I', 'assembler': 'hifiasm_meta'},
    {'sample': '1179I', 'assembler': 'myloasm'},
]

# ST lookup from Phase II / III results (for labelling)
ST_LOOKUP = {
    ('1044E', 'hifiasm_meta'): 'novel',
    ('1044E', 'myloasm'):      'novel',
    ('1044N', 'hifiasm_meta'): 'ST789',
    ('1044N', 'myloasm'):      'ST789',
    ('1179C', 'hifiasm_meta'): 'ST18/ST736',
    ('1179C', 'myloasm'):      'ST18',
    ('1179I', 'hifiasm_meta'): 'ST736',
    ('1179I', 'myloasm'):      'ST736',
}


# ── Helpers (mirrors extract_pbp5_neighborhood.py) ────────────────────────────

def load_isescan(isescan_tag_dir, seqid):
    """
    Find ISEScan TSV for a specific seqid within the ISEScan output dir.
    ISEScan places outputs in: {isescan_tag_dir}/{tmp.XXXXX}/{seqid}.fasta.tsv
    Returns list of IS element dicts; empty list if not found.
    """
    matches = list(Path(isescan_tag_dir).glob(f'**/{seqid}.fasta.tsv'))
    if not matches:
        return []
    rows = []
    with open(matches[0]) as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for row in rd:
            rows.append(row)
    return rows


def is_overlapping(feat, is_rows):
    for row in is_rows:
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
    'genome_id', 'sample', 'assembler', 'st', 'contig_id', 'rank',
    'gene', 'product', 'is_transposase',
    'is_family', 'is_complete', 'is_cluster',
    'genomic_start', 'genomic_end', 'strand',
    'plot_start', 'plot_end', 'plot_dir',
    'length_aa',
    'source',  # 'extra_contig' — for downstream joins with circular neighborhoods
]

rows_out = []
processed = 0

for m in MANIFEST:
    sample    = m['sample']
    assembler = m['assembler']
    tag       = f'{sample}_{assembler}'
    st        = ST_LOOKUP.get((sample, assembler), 'unknown')

    gbk_path = PROKKA_DIR / tag / f'{tag}.gbk'
    ise_tag_dir = ISESCAN_DIR / tag

    if not gbk_path.exists():
        print(f'[SKIP] No GBK for {tag} (no BLAST hits or not yet annotated)')
        continue

    print(f'[INFO] Processing {tag}...')

    # One GBK may contain multiple records (one per contig in the input FASTA)
    for record in SeqIO.parse(str(gbk_path), 'genbank'):
        contig_id = record.id  # Prokka-sanitized seqid

        # Load ISEScan results for this specific contig
        is_rows = load_isescan(ise_tag_dir, contig_id) if ise_tag_dir.exists() else []

        cds_feats = sorted(
            [f for f in record.features if f.type == 'CDS'],
            key=lambda f: int(f.location.start)
        )

        pbp5_idx = find_pbp5(cds_feats)
        if pbp5_idx is None:
            print(f'  [WARN] pbp5 not found in contig {contig_id} of {tag} — skipping')
            continue

        pbp5_feat = cds_feats[pbp5_idx]
        genome_id = f'{sample}__{assembler}__{contig_id}'
        print(f'  pbp5 in {contig_id} at index {pbp5_idx}, '
              f'location {pbp5_feat.location}')

        win_start = max(0, pbp5_idx - WINDOW)
        win_end   = min(len(cds_feats) - 1, pbp5_idx + WINDOW)
        window_feats = cds_feats[win_start : win_end + 1]

        for rank_abs, feat in enumerate(window_feats):
            rank = rank_abs - (pbp5_idx - win_start)   # 0 = pbp5

            gene    = feat.qualifiers.get('gene',    [''])[0]
            product = feat.qualifiers.get('product', ['hypothetical protein'])[0]
            aa_seq  = feat.qualifiers.get('translation', [''])[0]

            is_family, is_type, is_cluster = is_overlapping(feat, is_rows)

            is_transposase = 1 if (
                is_family or
                'transposase' in gene.lower() or
                'transposase' in product.lower() or
                re.search(r'\bIS[0-9A-Za-z]', gene) or
                re.search(r'\bIS[0-9A-Za-z]', product)
            ) else 0

            plot_start, plot_end, plot_dir = normalize_coords(feat, pbp5_feat)

            rows_out.append({
                'genome_id':   genome_id,
                'sample':      sample,
                'assembler':   assembler,
                'st':          st,
                'contig_id':   contig_id,
                'rank':        rank,
                'gene':        gene,
                'product':     product,
                'is_transposase': is_transposase,
                'is_family':   is_family,
                'is_complete': is_type,
                'is_cluster':  is_cluster,
                'genomic_start': int(feat.location.start),
                'genomic_end':   int(feat.location.end),
                'strand':        int(feat.location.strand) if feat.location.strand else 1,
                'plot_start':  plot_start,
                'plot_end':    plot_end,
                'plot_dir':    plot_dir,
                'length_aa':   len(aa_seq),
                'source':      'extra_contig',
            })
        processed += 1

# ── Write output ──────────────────────────────────────────────────────────────
import re  # already imported above via re.search

out_path = NCP_ROOT / 'pbp5_neighborhood_extra.tsv'
with open(out_path, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=FIELDNAMES, delimiter='\t')
    wr.writeheader()
    wr.writerows(rows_out)

print(f'\nProcessed {processed} contig(s); wrote {len(rows_out)} rows to {out_path}')
