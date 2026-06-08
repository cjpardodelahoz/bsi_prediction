#!/usr/bin/env python3
"""
extract_pbp5_isolates.py
Extract the ±5 gene neighborhood of pbp5 from Prokka-annotated Plasmidsaurus
isolate genomes, enriched with ISEScan IS element annotations.

Mirrors extract_pbp5_neighborhood.py but operates on the 12 cp18–cp33
isolate assemblies, writing to a separate output TSV that can be merged
with the patient MAG neighborhood table in the R plotting script.

Inputs (after rsyncing HPC outputs to local):
  analyses/enterococcus_diversity_III/prokka_isolates/cp{N}/cp{N}.gbk
  analyses/enterococcus_diversity_III/isescan_isolates/cp{N}/**/cp{N}.fasta.tsv
  analyses/enterococcus_diversity_III/isolate_genomes/isolate_mlst.tsv   (for ST labels)

Output:
  analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood_isolates.tsv

Run locally after rsyncing all HPC outputs:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/extract_pbp5_isolates.py
"""

from pathlib import Path
from Bio import SeqIO
import csv
import re

# -----------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------
LOCAL_ROOT = Path('/Users/pardodc/projects/bsi_prediction')
ANA_ROOT   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III'
OUT_DIR    = ANA_ROOT / 'pbp5_neighborhood'
OUT_DIR.mkdir(parents=True, exist_ok=True)

WINDOW = 5  # genes upstream and downstream of pbp5

# Valid cp labels (cp22/27/28/29 absent — failed assemblies)
VALID_LABELS = [
    'cp18', 'cp19', 'cp20', 'cp21',
    'cp23', 'cp24', 'cp25', 'cp26',
    'cp30', 'cp31', 'cp32', 'cp33',
]


# -----------------------------------------------------------------------
# Helper: load MLST results to get ST labels per isolate
# -----------------------------------------------------------------------
def load_mlst(mlst_tsv: Path) -> dict:
    """
    Return {label: st} mapping from isolate_mlst.tsv.
    mlst output: FILE\tSCHEME\tST\tadk\tatpA\tddl\tgdh\tgyd\tpstS\tpurK
    FILE column contains the full path; we extract the cp-label stem.
    """
    st_map = {}
    if not mlst_tsv.exists():
        print(f"[WARN] MLST TSV not found: {mlst_tsv} — ST labels will be 'unknown'")
        return st_map
    with open(mlst_tsv) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 3:
                continue
            stem = Path(parts[0]).stem   # e.g. "cp18"
            st   = parts[2]              # e.g. "18", "736", "-"
            if st == '-' or st == '?':
                st = 'unknown'
            elif st.isdigit():
                st = f'ST{st}'
            st_map[stem] = st
    return st_map


# -----------------------------------------------------------------------
# Helper: load ISEScan TSV (same logic as extract_pbp5_neighborhood.py)
# ISEScan places the TSV in a temp-named subdir:
#   {isescan_dir}/**/cp{N}.fasta.tsv
# -----------------------------------------------------------------------
def load_isescan(isescan_dir: Path, label: str) -> list:
    tsv_name = f'{label}.fasta.tsv'
    matches = list(isescan_dir.glob(f'**/{tsv_name}'))
    if not matches:
        return []
    rows = []
    with open(matches[0]) as fh:
        rd = csv.DictReader(fh, delimiter='\t')
        for row in rd:
            rows.append(row)
    return rows


def is_element_overlapping(feat, is_rows, isescan_seqid: str):
    """
    Return (family, type, cluster) of the first ISEScan element overlapping
    the feature on the same contig.

    NOTE: Prokka with --compliant renames contigs (e.g. contig_1 → EFMCP18_1),
    so the seqid in the Prokka GBK does NOT match the seqid in the ISEScan TSV.
    Callers must pass the ISESCAN seqID (derived from the sanitized FASTA header),
    not the Prokka record.id.  Use build_seqid_map() to obtain this mapping.
    """
    for row in is_rows:
        row_seqid = row.get('seqID', row.get('seqid', ''))
        if row_seqid != isescan_seqid:
            continue
        try:
            is_start = int(row['isBegin']) - 1  # 1-based → 0-based
            is_end   = int(row['isEnd'])
        except (KeyError, ValueError):
            continue
        feat_start = int(feat.location.start)
        feat_end   = int(feat.location.end)
        if feat_start < is_end and feat_end > is_start:
            return row.get('family', ''), row.get('type', ''), row.get('cluster', '')
    return '', '', ''


def build_seqid_map(records, is_rows: list) -> dict:
    """
    Map Prokka record.id → ISEScan seqID by positional correspondence.

    Prokka --compliant renames input contigs (contig_1 → EFMCP18_1), but
    ISEScan uses the original sanitized header (contig_1).  Both tools
    process contigs in the same input order, so positional matching is safe.

    Returns {prokka_record_id: isescan_seqid}.  If is_rows is empty (no IS
    elements detected) returns an identity map so callers don't need to
    special-case.
    """
    prokka_ids = [r.id for r in records]
    # Preserve first-seen order of ISEScan seqIDs
    seen = {}
    for row in is_rows:
        sid = row.get('seqID', row.get('seqid', ''))
        if sid and sid not in seen:
            seen[sid] = None
    isescan_ids = list(seen.keys())

    if not isescan_ids:
        # No IS elements — return identity map; IS checks will return empty
        return {pid: pid for pid in prokka_ids}

    mapping = {}
    for i, pid in enumerate(prokka_ids):
        mapping[pid] = isescan_ids[i] if i < len(isescan_ids) else pid
    return mapping


# -----------------------------------------------------------------------
# Helper: find pbp5 index in a CDS list
# -----------------------------------------------------------------------
def find_pbp5(cds_list: list) -> int | None:
    for i, feat in enumerate(cds_list):
        gene = feat.qualifiers.get('gene', [''])[0]
        if gene.lower() == 'pbp5':
            return i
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
    """
    pbp5_strand = int(pbp5_feat.location.strand)
    f_start = int(feat.location.start)
    f_end   = int(feat.location.end)
    f_strand = int(feat.location.strand)

    if pbp5_strand == 1:
        pbp5_ref = int(pbp5_feat.location.start)
        plot_start = f_start - pbp5_ref
        plot_end   = f_end   - pbp5_ref
        plot_dir   = f_strand
    else:
        pbp5_ref = int(pbp5_feat.location.end)
        plot_start = pbp5_ref - f_end
        plot_end   = pbp5_ref - f_start
        plot_dir   = -f_strand

    return plot_start, plot_end, plot_dir


# -----------------------------------------------------------------------
# Main processing loop
# -----------------------------------------------------------------------
def main():
    mlst_tsv = ANA_ROOT / 'isolate_genomes/isolate_mlst.tsv'
    st_map   = load_mlst(mlst_tsv)

    out_rows = []
    fieldnames = [
        'genome_id', 'label', 'sample', 'assembler', 'st',
        'gene_index',   # relative to pbp5 (0 = pbp5; negative = upstream; positive = downstream)
        'locus_tag', 'gene', 'product',
        'plot_start', 'plot_end', 'plot_dir',
        'is_family', 'is_type', 'is_cluster',
    ]

    for label in VALID_LABELS:
        gbk_path     = ANA_ROOT / f'prokka_isolates/{label}/{label}.gbk'
        isescan_dir  = ANA_ROOT / f'isescan_isolates/{label}'

        if not gbk_path.exists():
            print(f'[SKIP] GBK not found: {gbk_path}')
            continue

        st = st_map.get(label, 'unknown')
        is_rows = load_isescan(isescan_dir, label)

        print(f'[INFO] {label}  ST={st}  IS elements loaded: {len(is_rows)}')

        # Load all records from the multi-contig GBK; search for pbp5
        records = list(SeqIO.parse(gbk_path, 'genbank'))

        # Map Prokka record IDs → ISEScan seqIDs (positional; see build_seqid_map)
        seqid_map = build_seqid_map(records, is_rows)

        pbp5_record = None
        pbp5_cds_idx = None
        cds_list_for_record = None

        for record in records:
            cds_list = sorted(
                [f for f in record.features if f.type == 'CDS'],
                key=lambda f: int(f.location.start)
            )
            idx = find_pbp5(cds_list)
            if idx is not None:
                pbp5_record    = record
                pbp5_cds_idx   = idx
                cds_list_for_record = cds_list
                break

        if pbp5_record is None:
            print(f'[WARN] pbp5 not found in {label}.gbk — skipping')
            continue

        # The seqid used by ISEScan (original sanitized header, e.g. contig_1)
        # is different from the Prokka record.id (EFMCP18_1 after --compliant rename)
        isescan_seqid = seqid_map.get(pbp5_record.id, pbp5_record.id)

        pbp5_feat = cds_list_for_record[pbp5_cds_idx]
        window_start = max(0, pbp5_cds_idx - WINDOW)
        window_end   = min(len(cds_list_for_record), pbp5_cds_idx + WINDOW + 1)
        window_feats = cds_list_for_record[window_start:window_end]

        for feat in window_feats:
            gene_index = (cds_list_for_record.index(feat) - pbp5_cds_idx)
            plot_start, plot_end, plot_dir = normalize_coords(feat, pbp5_feat)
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
                'plot_start': plot_start,
                'plot_end':   plot_end,
                'plot_dir':   plot_dir,
                'is_family':  is_fam,
                'is_type':    is_type,
                'is_cluster': is_clust,
            })

        print(f'[INFO]   {label}: {len(window_feats)} features extracted around pbp5')

    out_path = OUT_DIR / 'neighborhood_isolates.tsv'
    with open(out_path, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\t')
        writer.writeheader()
        writer.writerows(out_rows)

    print(f'\n[DONE] {len(out_rows)} rows written to {out_path}')
    print(f'       Isolates processed: {len({r["label"] for r in out_rows})}')


if __name__ == '__main__':
    main()
