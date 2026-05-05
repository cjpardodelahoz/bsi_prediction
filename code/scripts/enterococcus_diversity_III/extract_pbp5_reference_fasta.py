#!/usr/bin/env python3
"""
extract_pbp5_reference_fasta.py
Extract the ±20 CDS window around pbp5 from each of the 9 patient Prokka GBKs.

For each genome:
  1. Parse Prokka GBK, collect all CDS features sorted by start position
  2. Locate pbp5 by /gene="pbp5" qualifier (fallback: product~"penicillin binding")
  3. Extract ±20 CDS around pbp5 (capped at contig boundaries)
  4. Output the sub-FASTA for the neighborhood window (for read mapping)
  5. Write coordinate manifest and per-gene annotation table

Run locally with biopython env:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/extract_pbp5_reference_fasta.py

Inputs:
  analyses/enterococcus_diversity_III/prokka/{prefix}/{prefix}.gbk  (10 genomes)

Outputs:
  analyses/enterococcus_diversity_III/neighborhood_references/neighborhood_coords.tsv
    columns: prefix, sample, st, seqid, nbhd_start, nbhd_end, pbp5_start, pbp5_end, pbp5_strand
    all coordinates 0-based half-open (BED-style)

  analyses/enterococcus_diversity_III/neighborhood_references/neighborhood_genes.tsv
    columns: prefix, sample, st, seqid, cds_index, locus_tag, gene, product,
             start, end, strand, dist_from_pbp5, is_pbp5

  analyses/enterococcus_diversity_III/neighborhood_references/{prefix}.fasta
    Sub-FASTA of the contig sliced to [nbhd_start, nbhd_end); FASTA header:
    >{prefix}|{seqid}|{nbhd_start}|{nbhd_end}
    (so mapping tools can recover full-chromosome coordinates by adding nbhd_start)
"""

from pathlib import Path
from Bio import SeqIO
import csv, sys

# -----------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------
LOCAL_ROOT = Path('/Users/pardodc/projects/bsi_prediction')
ANA_ROOT   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III'
OUT_DIR    = ANA_ROOT / 'neighborhood_references'
OUT_DIR.mkdir(parents=True, exist_ok=True)

WINDOW = 20  # CDS upstream and downstream of pbp5

# 9 patient genomes (DO reference excluded – no HiFi reads available)
GENOMES = [
    {
        'prefix':  '1044E__hifiasm_meta__s10_ctg000011c',
        'sample':  '1044E',
        'st':      'novel',
        'gbk':     ANA_ROOT / 'prokka/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.gbk',
    },
    {
        'prefix':  '1044E__myloasm__u444610ctg',
        'sample':  '1044E',
        'st':      'novel',
        'gbk':     ANA_ROOT / 'prokka/1044E__myloasm__u444610ctg/1044E__myloasm__u444610ctg.gbk',
    },
    {
        'prefix':  '1044N__hifiasm_meta__s3_ctg000004c',
        'sample':  '1044N',
        'st':      'ST789',
        'gbk':     ANA_ROOT / 'prokka/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.gbk',
    },
    {
        'prefix':  '1044N__myloasm__u856496ctg',
        'sample':  '1044N',
        'st':      'ST789',
        'gbk':     ANA_ROOT / 'prokka/1044N__myloasm__u856496ctg/1044N__myloasm__u856496ctg.gbk',
    },
    {
        'prefix':  '1179C__hifiasm_meta__s0_ctg000001c',
        'sample':  '1179C',
        'st':      'ST18',
        'gbk':     ANA_ROOT / 'prokka/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.gbk',
    },
    {
        'prefix':  '1179C__hifiasm_meta__s1_ctg000002c',
        'sample':  '1179C',
        'st':      'ST736',
        'gbk':     ANA_ROOT / 'prokka/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.gbk',
    },
    {
        'prefix':  '1179C__myloasm__u34442ctg',
        'sample':  '1179C',
        'st':      'ST18',
        'gbk':     ANA_ROOT / 'prokka/1179C__myloasm__u34442ctg/1179C__myloasm__u34442ctg.gbk',
    },
    {
        'prefix':  '1179I__hifiasm_meta__s1_ctg000002c',
        'sample':  '1179I',
        'st':      'ST736',
        'gbk':     ANA_ROOT / 'prokka/1179I__hifiasm_meta__s1_ctg000002c/1179I__hifiasm_meta__s1_ctg000002c.gbk',
    },
    {
        'prefix':  '1179I__myloasm__u1202231ctg',
        'sample':  '1179I',
        'st':      'ST736',
        'gbk':     ANA_ROOT / 'prokka/1179I__myloasm__u1202231ctg/1179I__myloasm__u1202231ctg.gbk',
    },
]

# -----------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------
coord_rows = []
gene_rows  = []

for g in GENOMES:
    prefix = g['prefix']
    gbk    = Path(g['gbk'])

    if not gbk.exists():
        print(f'[WARN] GBK not found, skipping: {gbk}', file=sys.stderr)
        continue

    # Parse the first (and only expected) record
    records = list(SeqIO.parse(gbk, 'genbank'))
    if not records:
        print(f'[WARN] No records in {gbk}', file=sys.stderr)
        continue
    rec = records[0]
    seqid = rec.id

    # Collect all CDS features sorted by start
    cds_feats = sorted(
        [f for f in rec.features if f.type == 'CDS'],
        key=lambda f: int(f.location.start)
    )

    if not cds_feats:
        print(f'[WARN] No CDS features in {gbk}', file=sys.stderr)
        continue

    # Locate pbp5
    pbp5_idx = None
    for i, f in enumerate(cds_feats):
        gene    = f.qualifiers.get('gene', [''])[0]
        product = f.qualifiers.get('product', [''])[0].lower()
        if gene.lower() == 'pbp5' or 'penicillin binding' in product:
            pbp5_idx = i
            break

    if pbp5_idx is None:
        print(f'[WARN] pbp5 not found in {prefix}', file=sys.stderr)
        continue

    pbp5_feat = cds_feats[pbp5_idx]
    pbp5_start  = int(pbp5_feat.location.start)   # 0-based
    pbp5_end    = int(pbp5_feat.location.end)
    pbp5_strand = pbp5_feat.location.strand

    # ±20 CDS window (capped at contig boundaries)
    win_start_idx = max(0, pbp5_idx - WINDOW)
    win_end_idx   = min(len(cds_feats) - 1, pbp5_idx + WINDOW)

    window_feats = cds_feats[win_start_idx: win_end_idx + 1]

    # Genomic coordinates of the window (add 200 bp flanking buffer)
    BUFFER    = 200
    nbhd_start = max(0, int(window_feats[0].location.start) - BUFFER)
    nbhd_end   = min(len(rec.seq), int(window_feats[-1].location.end) + BUFFER)

    # Save coordinate row
    coord_rows.append({
        'prefix':       prefix,
        'sample':       g['sample'],
        'st':           g['st'],
        'seqid':        seqid,
        'nbhd_start':   nbhd_start,
        'nbhd_end':     nbhd_end,
        'pbp5_start':   pbp5_start,
        'pbp5_end':     pbp5_end,
        'pbp5_strand':  pbp5_strand,
    })

    # Save gene rows
    for f in window_feats:
        lt      = f.qualifiers.get('locus_tag', [''])[0]
        gene    = f.qualifiers.get('gene', [''])[0]
        product = f.qualifiers.get('product', [''])[0]
        fstart  = int(f.location.start)
        fend    = int(f.location.end)
        fstrand = f.location.strand
        is_pbp5 = (gene.lower() == 'pbp5')
        dist    = int(f.location.start) - pbp5_start  # signed distance

        gene_rows.append({
            'prefix':         prefix,
            'sample':         g['sample'],
            'st':             g['st'],
            'seqid':          seqid,
            'locus_tag':      lt,
            'gene':           gene,
            'product':        product,
            'start':          fstart,
            'end':            fend,
            'strand':         fstrand,
            'dist_from_pbp5': dist,
            'is_pbp5':        int(is_pbp5),
        })

    # Write sub-FASTA
    subseq = rec.seq[nbhd_start:nbhd_end]
    fasta_path = OUT_DIR / f'{prefix}.fasta'
    with open(fasta_path, 'w') as fh:
        fh.write(f'>{prefix}|{seqid}|{nbhd_start}|{nbhd_end}\n')
        # wrap at 60 chars
        for i in range(0, len(subseq), 60):
            fh.write(str(subseq[i:i+60]) + '\n')

    print(f'[OK] {prefix}: nbhd [{nbhd_start}, {nbhd_end}), pbp5 at {pbp5_start}–{pbp5_end} ({pbp5_strand:+d})')

# Write coordinate manifest
coords_tsv = OUT_DIR / 'neighborhood_coords.tsv'
coord_fields = ['prefix','sample','st','seqid','nbhd_start','nbhd_end',
                'pbp5_start','pbp5_end','pbp5_strand']
with open(coords_tsv, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=coord_fields, delimiter='\t')
    wr.writeheader()
    wr.writerows(coord_rows)

# Write gene annotation table
genes_tsv = OUT_DIR / 'neighborhood_genes.tsv'
gene_fields = ['prefix','sample','st','seqid','locus_tag','gene','product',
               'start','end','strand','dist_from_pbp5','is_pbp5']
with open(genes_tsv, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=gene_fields, delimiter='\t')
    wr.writeheader()
    wr.writerows(gene_rows)

print(f'\nWrote {len(coord_rows)} genomes to {coords_tsv}')
print(f'Wrote {len(gene_rows)} gene rows to {genes_tsv}')
