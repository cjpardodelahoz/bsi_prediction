#!/usr/bin/env python3
"""
extract_pbp5_isolates_1044.py
Extract +/-5 gene neighbourhood of pbp5 from patient 1044 Plasmidsaurus isolate
Prokka GBKs, enriched with ISEScan IS element annotations.

Mirrors extract_pbp5_isolates.py but uses _1044 directories and labels.

Inputs (after rsyncing HPC outputs to local):
  analyses/enterococcus_diversity_III/prokka_isolates_1044/{label}/{label}.gbk
  analyses/enterococcus_diversity_III/isescan_isolates_1044/{label}/**/*.fasta.tsv
  analyses/enterococcus_diversity_III/isolate_genomes_1044/isolate_mlst.tsv

Output:
  analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood_isolates_1044.tsv

Run locally:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/extract_pbp5_isolates_1044.py
"""

from pathlib import Path
from Bio import SeqIO
import csv

LOCAL_ROOT = Path('/Users/pardodc/projects/bsi_prediction')
ANA_ROOT   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III'
OUT_DIR    = ANA_ROOT / 'pbp5_neighborhood'
OUT_DIR.mkdir(parents=True, exist_ok=True)

WINDOW = 5

VALID_LABELS = [
    'cp4.2', 'cp8.2', 'cp10.2', 'cp12.2',
    'cp14.2s', 'cp16.2s', 'cp14.2b', 'cp16.2b',
]


def load_mlst(mlst_tsv):
    st_map = {}
    if not mlst_tsv.exists():
        print(f'[WARN] MLST TSV not found: {mlst_tsv}')
        return st_map
    with open(mlst_tsv) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 3:
                continue
            stem = Path(parts[0]).stem
            st = parts[2]
            if st in ('-', '?'):
                st = 'unknown'
            elif st.isdigit():
                st = f'ST{st}'
            st_map[stem] = st
    return st_map


def load_isescan(isescan_dir, label):
    tsv_name = f'{label}.fasta.tsv'
    matches = list(isescan_dir.glob(f'**/{tsv_name}'))
    if not matches:
        return []
    rows = []
    with open(matches[0]) as fh:
        for row in csv.DictReader(fh, delimiter='\t'):
            rows.append(row)
    return rows


def is_element_overlapping(feat, is_rows, isescan_seqid):
    for row in is_rows:
        row_seqid = row.get('seqID', row.get('seqid', ''))
        if row_seqid != isescan_seqid:
            continue
        try:
            is_start = int(row['isBegin']) - 1
            is_end   = int(row['isEnd'])
        except (KeyError, ValueError):
            continue
        if int(feat.location.start) < is_end and int(feat.location.end) > is_start:
            return row.get('family', ''), row.get('type', ''), row.get('cluster', '')
    return '', '', ''


def build_seqid_map(records, is_rows):
    prokka_ids = [r.id for r in records]
    seen = {}
    for row in is_rows:
        sid = row.get('seqID', row.get('seqid', ''))
        if sid and sid not in seen:
            seen[sid] = None
    isescan_ids = list(seen.keys())
    if not isescan_ids:
        return {pid: pid for pid in prokka_ids}
    return {pid: (isescan_ids[i] if i < len(isescan_ids) else pid)
            for i, pid in enumerate(prokka_ids)}


def find_pbp5(cds_list):
    for i, feat in enumerate(cds_list):
        if feat.qualifiers.get('gene', [''])[0].lower() == 'pbp5':
            return i
    for i, feat in enumerate(cds_list):
        if 'penicillin binding protein 2' in feat.qualifiers.get('product', [''])[0].lower():
            return i
    return None


def normalize_coords(feat, pbp5_feat):
    pbp5_strand = int(pbp5_feat.location.strand)
    f_start = int(feat.location.start)
    f_end   = int(feat.location.end)
    f_strand = int(feat.location.strand)
    if pbp5_strand == 1:
        ref = int(pbp5_feat.location.start)
        return f_start - ref, f_end - ref, f_strand
    else:
        ref = int(pbp5_feat.location.end)
        return ref - f_end, ref - f_start, -f_strand


def main():
    mlst_tsv = ANA_ROOT / 'isolate_genomes_1044/isolate_mlst.tsv'
    st_map   = load_mlst(mlst_tsv)

    fieldnames = [
        'genome_id', 'label', 'sample', 'assembler', 'st',
        'gene_index', 'locus_tag', 'gene', 'product',
        'plot_start', 'plot_end', 'plot_dir',
        'is_family', 'is_type', 'is_cluster',
    ]
    out_rows = []

    for label in VALID_LABELS:
        gbk_path    = ANA_ROOT / f'prokka_isolates_1044/{label}/{label}.gbk'
        isescan_dir = ANA_ROOT / f'isescan_isolates_1044/{label}'

        if not gbk_path.exists():
            print(f'[SKIP] GBK not found: {gbk_path}')
            continue

        st = st_map.get(label, 'unknown')
        is_rows = load_isescan(isescan_dir, label)
        print(f'[INFO] {label}  ST={st}  IS elements: {len(is_rows)}')

        records = list(SeqIO.parse(gbk_path, 'genbank'))
        seqid_map = build_seqid_map(records, is_rows)

        pbp5_record = pbp5_cds_idx = cds_list_for_record = None
        for record in records:
            cds_list = sorted(
                [f for f in record.features if f.type == 'CDS'],
                key=lambda f: int(f.location.start)
            )
            idx = find_pbp5(cds_list)
            if idx is not None:
                pbp5_record, pbp5_cds_idx, cds_list_for_record = record, idx, cds_list
                break

        if pbp5_record is None:
            print(f'[WARN] pbp5 not found in {label}.gbk — skipping')
            continue

        isescan_seqid = seqid_map.get(pbp5_record.id, pbp5_record.id)
        pbp5_feat = cds_list_for_record[pbp5_cds_idx]
        w_start = max(0, pbp5_cds_idx - WINDOW)
        w_end   = min(len(cds_list_for_record), pbp5_cds_idx + WINDOW + 1)

        for feat in cds_list_for_record[w_start:w_end]:
            gene_index = cds_list_for_record.index(feat) - pbp5_cds_idx
            ps, pe, pd = normalize_coords(feat, pbp5_feat)
            is_fam, is_type, is_clust = is_element_overlapping(feat, is_rows, isescan_seqid)
            out_rows.append({
                'genome_id':  f'{label}__plasmidsaurus__assembly',
                'label':      label,
                'sample':     label,
                'assembler':  'plasmidsaurus',
                'st':         st,
                'gene_index': gene_index,
                'locus_tag':  feat.qualifiers.get('locus_tag', [''])[0],
                'gene':       feat.qualifiers.get('gene', [''])[0],
                'product':    feat.qualifiers.get('product', [''])[0],
                'plot_start': ps, 'plot_end': pe, 'plot_dir': pd,
                'is_family':  is_fam, 'is_type': is_type, 'is_cluster': is_clust,
            })

        print(f'[INFO]   {label}: {w_end - w_start} features extracted around pbp5')

    out_path = OUT_DIR / 'neighborhood_isolates_1044.tsv'
    with open(out_path, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(out_rows)

    print(f'\n[DONE] {len(out_rows)} rows -> {out_path}')
    print(f'       Isolates processed: {len({r["label"] for r in out_rows})}')


if __name__ == '__main__':
    main()
