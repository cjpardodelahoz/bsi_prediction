#!/usr/bin/env python3
"""
extract_pbp5_neighborhood.py
Extract the ±5 gene neighborhood of pbp5 from Prokka-annotated E. faecium
GBK files, enriched with ISEScan IS element family annotations.

For each of the 9 patient genomes + the reference E. faecium DO (10 total):
  1. Parse Prokka GBK (or reference DO GBK)
  2. Collect all CDS features sorted by genomic position
  3. Locate pbp5 by /gene="pbp5" qualifier (fallback: product containing
     "penicillin binding protein 2")
  4. Extract 5 CDS features upstream and 5 downstream by list index
     (strand-aware: "upstream" = lower index if pbp5 on + strand, higher
     index if on - strand, i.e., purely by sorted position index)
  5. For each feature in window: check overlap with ISEScan IS elements;
     annotate with IS family, type (complete/partial), and cluster
  6. Normalize coordinates so pbp5 always points right in the plot:
     - if pbp5 strand == -1: plot_start = pbp5.end - feat.end,
                              plot_end   = pbp5.end - feat.start,
                              plot_dir   = -feat.strand
     - if pbp5 strand == +1: plot_start = feat.start - pbp5.start,
                              plot_end   = feat.end   - pbp5.start,
                              plot_dir   = feat.strand

Run locally after rsyncing HPC outputs:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/extract_pbp5_neighborhood.py

Inputs (all local after rsync):
  analyses/enterococcus_diversity_III/prokka/{prefix}/{prefix}.gbk
  analyses/enterococcus_diversity_III/isescan/{prefix}/{safe_id}.fasta.tsv
  misc_files/enterococcus_diversity/efaecium_DO.gbk  (reference)

Output:
  analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood.tsv
"""

from pathlib import Path
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature
import csv
import re
import glob

# -----------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------
LOCAL_ROOT = Path('/Users/pardodc/projects/bsi_prediction')
ANA_ROOT   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III'
OUT_DIR    = ANA_ROOT / 'pbp5_neighborhood'
OUT_DIR.mkdir(parents=True, exist_ok=True)

WINDOW = 5  # genes upstream and downstream of pbp5

# Genome manifest: (genome_id, sample, assembler, ST, gbk_path, isescan_tsv)
# isescan_tsv is None for the reference (DO already has CDS transposases annotated)
# safe_id is the sanitized sequence ID matching ISEScan output
GENOMES = [
    {
        'genome_id': 'DO_reference',
        'sample':    'DO',
        'assembler': 'reference',
        'st':        'ST17',
        'gbk':       LOCAL_ROOT / 'misc_files/enterococcus_diversity/efaecium_DO.gbk',
        'isescan_dir': None,
        'safe_id':   None,
    },
    {
        'genome_id': '1044E__hifiasm_meta__s10_ctg000011c',
        'sample':    '1044E',
        'assembler': 'hifiasm_meta',
        'st':        'novel',
        'gbk':       ANA_ROOT / 'prokka/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1044E__hifiasm_meta__s10_ctg000011c',
        'safe_id':   's10_ctg000011c',
    },
    {
        'genome_id': '1044E__myloasm__u444610ctg',
        'sample':    '1044E',
        'assembler': 'myloasm',
        'st':        'novel',
        'gbk':       ANA_ROOT / 'prokka/1044E__myloasm__u444610ctg/1044E__myloasm__u444610ctg.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1044E__myloasm__u444610ctg',
        'safe_id':   'u444610ctg',
    },
    {
        'genome_id': '1044N__hifiasm_meta__s3_ctg000004c',
        'sample':    '1044N',
        'assembler': 'hifiasm_meta',
        'st':        'ST789',
        'gbk':       ANA_ROOT / 'prokka/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1044N__hifiasm_meta__s3_ctg000004c',
        'safe_id':   's3_ctg000004c',
    },
    {
        'genome_id': '1044N__myloasm__u856496ctg',
        'sample':    '1044N',
        'assembler': 'myloasm',
        'st':        'ST789',
        'gbk':       ANA_ROOT / 'prokka/1044N__myloasm__u856496ctg/1044N__myloasm__u856496ctg.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1044N__myloasm__u856496ctg',
        'safe_id':   'u856496ctg',
    },
    {
        'genome_id': '1179C__hifiasm_meta__s0_ctg000001c',
        'sample':    '1179C',
        'assembler': 'hifiasm_meta',
        'st':        'ST18',
        'gbk':       ANA_ROOT / 'prokka/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1179C__hifiasm_meta__s0_ctg000001c',
        'safe_id':   's0_ctg000001c',
    },
    {
        'genome_id': '1179C__hifiasm_meta__s1_ctg000002c',
        'sample':    '1179C',
        'assembler': 'hifiasm_meta',
        'st':        'ST736',
        'gbk':       ANA_ROOT / 'prokka/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1179C__hifiasm_meta__s1_ctg000002c',
        'safe_id':   's1_ctg000002c',
    },
    {
        'genome_id': '1179C__myloasm__u34442ctg',
        'sample':    '1179C',
        'assembler': 'myloasm',
        'st':        'ST18',
        'gbk':       ANA_ROOT / 'prokka/1179C__myloasm__u34442ctg/1179C__myloasm__u34442ctg.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1179C__myloasm__u34442ctg',
        'safe_id':   'u34442ctg',
    },
    {
        'genome_id': '1179I__hifiasm_meta__s1_ctg000002c',
        'sample':    '1179I',
        'assembler': 'hifiasm_meta',
        'st':        'ST736',
        'gbk':       ANA_ROOT / 'prokka/1179I__hifiasm_meta__s1_ctg000002c/1179I__hifiasm_meta__s1_ctg000002c.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1179I__hifiasm_meta__s1_ctg000002c',
        'safe_id':   's1_ctg000002c',
    },
    {
        'genome_id': '1179I__myloasm__u1202231ctg',
        'sample':    '1179I',
        'assembler': 'myloasm',
        'st':        'ST736',
        'gbk':       ANA_ROOT / 'prokka/1179I__myloasm__u1202231ctg/1179I__myloasm__u1202231ctg.gbk',
        'isescan_dir': ANA_ROOT / 'isescan/1179I__myloasm__u1202231ctg',
        'safe_id':   'u1202231ctg',
    },
]


# -----------------------------------------------------------------------
# Helper: load ISEScan TSV into a list of dicts
# -----------------------------------------------------------------------
def load_isescan(isescan_dir, safe_id):
    """
    Find the ISEScan TSV for this genome under isescan_dir.
    ISEScan places the TSV in a temp-named subdir:
      {isescan_dir}/{tmp.XXXXX}/{safe_id}.fasta.tsv
    Use a glob to locate it regardless of temp dir name.
    Returns list of IS element dicts; empty list if not found.
    """
    if isescan_dir is None:
        return []
    matches = list(Path(isescan_dir).glob(f'**/{safe_id}.fasta.tsv'))
    if not matches:
        return []
    rows = []
    with open(matches[0]) as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for row in rd:
            rows.append(row)
    return rows


def is_element_overlapping(feat, is_rows):
    """
    Return (family, type, cluster) of the first ISEScan IS element overlapping
    feature location, or ('', '', '') if none.
    Coordinates: ISEScan isBegin/isEnd are 1-based inclusive.
    BioPython FeatureLocation: 0-based, end-exclusive.
    """
    for row in is_rows:
        try:
            is_start = int(row['isBegin']) - 1  # convert to 0-based
            is_end   = int(row['isEnd'])
        except (KeyError, ValueError):
            continue
        feat_start = int(feat.location.start)
        feat_end   = int(feat.location.end)
        if feat_start < is_end and feat_end > is_start:
            return row.get('family', ''), row.get('type', ''), row.get('cluster', '')
    return '', '', ''


# -----------------------------------------------------------------------
# Helper: find pbp5 in a list of CDS features
# -----------------------------------------------------------------------
def find_pbp5(cds_list):
    """Find pbp5 by /gene qualifier; fallback to product keyword."""
    for i, feat in enumerate(cds_list):
        gene = feat.qualifiers.get('gene', [''])[0]
        if gene.lower() == 'pbp5':
            return i
    # fallback: product contains "penicillin binding protein 2"
    for i, feat in enumerate(cds_list):
        product = feat.qualifiers.get('product', [''])[0].lower()
        if 'penicillin binding protein 2' in product:
            return i
    return None


# -----------------------------------------------------------------------
# Helper: normalize coordinates relative to pbp5 orientation
# -----------------------------------------------------------------------
def normalize_coords(feat, pbp5_feat):
    """
    Return (plot_start, plot_end, plot_dir) normalized so pbp5 points right.
    plot_start < plot_end always; plot_dir: +1 = rightward, -1 = leftward.
    All coordinates are in bp relative to pbp5's transcriptional start (TSS).
    """
    pbp5_strand = int(pbp5_feat.location.strand)
    f_start = int(feat.location.start)
    f_end   = int(feat.location.end)
    f_strand = int(feat.location.strand) if feat.location.strand is not None else 1

    if pbp5_strand == -1:
        # pbp5 TSS is at pbp5.end (highest coord)
        pbp5_tss = int(pbp5_feat.location.end)
        plot_start = pbp5_tss - f_end
        plot_end   = pbp5_tss - f_start
        plot_dir   = -f_strand
    else:
        # pbp5 TSS is at pbp5.start (lowest coord)
        pbp5_tss = int(pbp5_feat.location.start)
        plot_start = f_start - pbp5_tss
        plot_end   = f_end   - pbp5_tss
        plot_dir   = f_strand

    return plot_start, plot_end, plot_dir


# -----------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------
FIELDNAMES = [
    'genome_id', 'sample', 'assembler', 'st', 'rank',
    'gene', 'product', 'is_transposase',
    'is_family', 'is_complete', 'is_cluster',
    'genomic_start', 'genomic_end', 'strand',
    'plot_start', 'plot_end', 'plot_dir',
    'length_aa',
]

rows_out = []

for genome in GENOMES:
    gid     = genome['genome_id']
    gbk_p   = genome['gbk']
    ise_dir = genome['isescan_dir']
    safe_id = genome['safe_id']
    sample  = genome['sample']
    asm     = genome['assembler']
    st      = genome['st']

    if not Path(gbk_p).exists():
        print(f'[WARN] GBK not found, skipping: {gbk_p}')
        continue

    print(f'[INFO] Processing {gid}...')

    # Load ISEScan results
    is_rows = load_isescan(ise_dir, safe_id)
    print(f'  ISEScan IS elements: {len(is_rows)}')

    # Parse GBK — take first (and only) record for these complete chromosomes
    record = next(SeqIO.parse(str(gbk_p), 'genbank'))

    # Collect CDS features sorted by start position
    cds_feats = sorted(
        [f for f in record.features if f.type == 'CDS'],
        key=lambda f: int(f.location.start)
    )
    print(f'  CDS features: {len(cds_feats)}')

    # Find pbp5
    pbp5_idx = find_pbp5(cds_feats)
    if pbp5_idx is None:
        print(f'  [WARN] pbp5 not found in {gid} — skipping')
        continue
    pbp5_feat = cds_feats[pbp5_idx]
    pbp5_gene = pbp5_feat.qualifiers.get('gene', ['pbp5'])[0]
    print(f'  pbp5 index: {pbp5_idx}, location: {pbp5_feat.location}')

    # Extract window: indices pbp5_idx-WINDOW to pbp5_idx+WINDOW
    win_start = max(0, pbp5_idx - WINDOW)
    win_end   = min(len(cds_feats) - 1, pbp5_idx + WINDOW)
    window_feats = cds_feats[win_start : win_end + 1]

    for feat in window_feats:
        idx = cds_feats.index(feat)
        rank = idx - pbp5_idx

        gene    = feat.qualifiers.get('gene', [''])[0]
        product = feat.qualifiers.get('product', ['hypothetical protein'])[0]
        locus   = feat.qualifiers.get('locus_tag', [''])[0]
        transl  = feat.qualifiers.get('translation', [''])[0]
        length_aa = len(transl) if transl else 0

        # Use gene name if available, else for transposases extract IS family,
        # else abbreviate hypothetical protein
        if gene:
            gene_label = gene
        elif is_transposase:
            # Extract IS family name from product, e.g. "IS4 transposase" → "IS4"
            # "IS891/IS1136/IS1341 family transposase" → "IS891"
            fam_match = re.search(r'\b(IS\d+)\b', product)
            gene_label = fam_match.group(1) if fam_match else 'Tnp'
        else:
            gene_label = 'hyp.'

        # Flag transposases / integrases
        prod_lower = product.lower()
        is_transposase = any(kw in prod_lower for kw in
                             ('transpos', 'integrase', 'insertion sequence', 'is element'))

        # Check ISEScan overlap
        is_family, is_complete, is_cluster = is_element_overlapping(feat, is_rows)

        # Normalized plot coordinates
        plot_start, plot_end, plot_dir = normalize_coords(feat, pbp5_feat)

        rows_out.append({
            'genome_id':    gid,
            'sample':       sample,
            'assembler':    asm,
            'st':           st,
            'rank':         rank,
            'gene':         gene_label,
            'product':      product,
            'is_transposase': is_transposase,
            'is_family':    is_family,
            'is_complete':  is_complete,
            'is_cluster':   is_cluster,
            'genomic_start': int(feat.location.start),
            'genomic_end':   int(feat.location.end),
            'strand':        int(feat.location.strand) if feat.location.strand is not None else 0,
            'plot_start':    plot_start,
            'plot_end':      plot_end,
            'plot_dir':      plot_dir,
            'length_aa':     length_aa,
        })

# Write output
out_tsv = OUT_DIR / 'neighborhood.tsv'
with open(out_tsv, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=FIELDNAMES, delimiter='\t')
    wr.writeheader()
    wr.writerows(rows_out)

print(f'\n[INFO] Written {len(rows_out)} rows to {out_tsv}')
print(f'[INFO] Genomes processed: {len(set(r["genome_id"] for r in rows_out))}')
