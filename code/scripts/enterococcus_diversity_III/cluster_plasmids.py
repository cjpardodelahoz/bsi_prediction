#!/usr/bin/env python3
"""
cluster_plasmids.py
Phase IX-A (local post-processing): cluster non-chromosomal contigs from all
9 Plasmidsaurus isolates based on all-vs-all BLASTn results.

Clustering criteria:
  - pident >= 90 %
  - Coverage of the shorter contig >= 70 %  (multiple HSPs merged per pair)

Fragment detection (within a group):
  - Contig F is a fragment of contig P if:
      len(P) >= 3 × len(F)  AND
      merged HSP coverage of F by hits against P alone >= 85 %

Inputs (rsync from HPC after blastn_plasmids.sh completes):
  analyses/enterococcus_diversity_III/plasmid_clustering/blastn_all_vs_all.tsv
  analyses/enterococcus_diversity_III/plasmid_clustering/contig_metadata.tsv

Outputs:
  analyses/enterococcus_diversity_III/plasmid_clustering/plasmid_groups.tsv
      contig_id | isolate | size_bp | group | is_fragment | fragment_of
  analyses/enterococcus_diversity_III/plasmid_clustering/plasmid_presence_absence.tsv
      group | group_size | cp18 | cp19 | cp20 | cp21 | cp23 | cp30 | cp31 | cp32 | cp33
      (values: present / fragment / absent)

Run locally with biopython or python3 env:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/cluster_plasmids.py
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

# ── Config ────────────────────────────────────────────────────────────────────
LOCAL_ROOT  = Path('/Users/pardodc/projects/bsi_prediction')
CLUST_DIR   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III/plasmid_clustering'
BLAST_TSV   = CLUST_DIR / 'blastn_all_vs_all.tsv'
META_TSV    = CLUST_DIR / 'contig_metadata.tsv'
GROUPS_TSV  = CLUST_DIR / 'plasmid_groups.tsv'
PA_TSV      = CLUST_DIR / 'plasmid_presence_absence.tsv'

PIDENT_THRESH   = 90.0   # % identity threshold for clustering
COV_THRESH      = 0.70   # fraction of shorter contig that must be covered
FRAG_COV_THRESH = 0.85   # fraction of small contig covered by single larger
FRAG_SIZE_RATIO = 3.0    # parent must be >= 3x the size of the fragment

ISOLATES = ['cp18', 'cp19', 'cp20', 'cp21', 'cp23',
            'cp30', 'cp31', 'cp32', 'cp33']


# ── Union-Find ────────────────────────────────────────────────────────────────
class UF:
    def __init__(self):
        self.parent = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[ra] = rb


# ── Interval helpers ──────────────────────────────────────────────────────────
def merge_intervals(ivs):
    """Merge overlapping (start, end) intervals; return total covered bases."""
    ivs = sorted((min(a, b), max(a, b)) for a, b in ivs)
    merged = []
    for s, e in ivs:
        if merged and s <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append([s, e])
    return sum(e - s + 1 for s, e in merged)


# ── Load metadata ─────────────────────────────────────────────────────────────
def load_metadata(path):
    """Return {contig_id: {'isolate': ..., 'size_bp': int}}."""
    meta = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        for row in reader:
            meta[row['contig_id']] = {
                'isolate':  row['isolate'],
                'size_bp':  int(row['size_bp']),
            }
    return meta


# ── Load BLAST and compute pairwise coverage ──────────────────────────────────
def load_blast(path, meta):
    """
    Parse BLASTn outfmt-6 (+ qlen slen) and compute pairwise max coverage.
    Returns dict: (q, s) -> {'pident': max_pident, 'qcov': float, 'scov': float}
    for pairs where pident >= PIDENT_THRESH after merging all HSPs.
    """
    # Accumulate HSPs per pair
    hsps = defaultdict(lambda: {'pident': [], 'q_ivs': [], 's_ivs': [],
                                 'qlen': 0, 'slen': 0})
    col_names = ['qseqid', 'sseqid', 'pident', 'length', 'mismatch',
                 'gapopen', 'qstart', 'qend', 'sstart', 'send',
                 'evalue', 'bitscore', 'qlen', 'slen']
    with open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            parts = line.rstrip().split('\t')
            if len(parts) < 14:
                continue
            row = dict(zip(col_names, parts))
            q, s = row['qseqid'], row['sseqid']
            if q == s:
                continue  # skip self-hits
            if q not in meta or s not in meta:
                continue
            pi = float(row['pident'])
            key = (q, s)
            hsps[key]['pident'].append(pi)
            hsps[key]['q_ivs'].append((int(row['qstart']), int(row['qend'])))
            hsps[key]['s_ivs'].append((int(row['sstart']), int(row['send'])))
            hsps[key]['qlen'] = int(row['qlen'])
            hsps[key]['slen'] = int(row['slen'])

    pairs = {}
    for (q, s), d in hsps.items():
        max_pi = max(d['pident'])
        if max_pi < PIDENT_THRESH:
            continue
        qcov = merge_intervals(d['q_ivs']) / d['qlen']
        scov = merge_intervals(d['s_ivs']) / d['slen']
        pairs[(q, s)] = {'pident': max_pi, 'qcov': qcov, 'scov': scov}
    return pairs


# ── Main ──────────────────────────────────────────────────────────────────────
def main():
    if not BLAST_TSV.exists():
        sys.exit(f'[ERROR] BLAST TSV not found: {BLAST_TSV}\n'
                 'Run blastn_plasmids.sh on HPC first, then rsync results.')
    if not META_TSV.exists():
        sys.exit(f'[ERROR] Metadata TSV not found: {META_TSV}')

    CLUST_DIR.mkdir(parents=True, exist_ok=True)

    print('[INFO] Loading contig metadata...')
    meta = load_metadata(META_TSV)
    print(f'[INFO]   {len(meta)} plasmid contigs')

    print('[INFO] Loading BLAST results...')
    pairs = load_blast(BLAST_TSV, meta)
    print(f'[INFO]   {len(pairs)} directed pairs pass pident >= {PIDENT_THRESH}%')

    # Build Union-Find: link contigs where shorter-contig coverage >= COV_THRESH
    uf = UF()
    for cid in meta:
        uf.find(cid)  # ensure all nodes exist

    linked = 0
    for (q, s), d in pairs.items():
        ql = meta[q]['size_bp']
        sl = meta[s]['size_bp']
        shorter_cov = d['qcov'] if ql <= sl else d['scov']
        if shorter_cov >= COV_THRESH:
            uf.union(q, s)
            linked += 1
    print(f'[INFO]   {linked} pairs linked at >= {COV_THRESH*100:.0f}% shorter-contig coverage')

    # Collect connected components → plasmid groups
    groups = defaultdict(list)
    for cid in meta:
        groups[uf.find(cid)].append(cid)

    # Sort groups by total size descending and assign names G01, G02, ...
    group_list = sorted(groups.values(),
                        key=lambda g: sum(meta[c]['size_bp'] for c in g),
                        reverse=True)
    group_name = {}
    for i, members in enumerate(group_list, 1):
        gn = f'G{i:02d}'
        for cid in members:
            group_name[cid] = gn

    print(f'[INFO]   {len(group_list)} plasmid groups identified')

    # Fragment detection: within each group, flag small contigs whose sequence
    # is largely contained within a single larger contig.
    frag_of = {}   # contig_id -> parent_contig_id (if fragment)
    # Build per-pair coverage of q by s (already have it in pairs dict)
    for (q, s), d in pairs.items():
        if q in frag_of:
            continue  # already flagged
        if group_name.get(q) != group_name.get(s):
            continue  # different groups
        ql = meta[q]['size_bp']
        sl = meta[s]['size_bp']
        if sl < FRAG_SIZE_RATIO * ql:
            continue  # s is not large enough to be the parent
        if d['qcov'] >= FRAG_COV_THRESH:
            frag_of[q] = s

    print(f'[INFO]   {len(frag_of)} contigs flagged as fragments')

    # Write plasmid_groups.tsv
    with open(GROUPS_TSV, 'w') as fh:
        fh.write('contig_id\tisolate\tsize_bp\tgroup\tis_fragment\tfragment_of\n')
        for glist in group_list:
            for cid in sorted(glist):
                iso  = meta[cid]['isolate']
                size = meta[cid]['size_bp']
                gn   = group_name[cid]
                is_f = cid in frag_of
                parent = frag_of.get(cid, '')
                fh.write(f'{cid}\t{iso}\t{size}\t{gn}\t{is_f}\t{parent}\n')
    print(f'[OK] Wrote {GROUPS_TSV}')

    # Write presence/absence matrix
    # Values: present | fragment | absent
    with open(PA_TSV, 'w') as fh:
        header = ['group', 'group_size_bp', 'n_contigs'] + ISOLATES
        fh.write('\t'.join(header) + '\n')
        for glist in group_list:
            gn        = group_name[glist[0]]
            g_size    = sum(meta[c]['size_bp'] for c in glist)
            n_contigs = len(glist)
            row = [gn, str(g_size), str(n_contigs)]
            for iso in ISOLATES:
                iso_contigs = [c for c in glist if meta[c]['isolate'] == iso]
                if not iso_contigs:
                    row.append('absent')
                elif any(c not in frag_of for c in iso_contigs):
                    row.append('present')
                else:
                    row.append('fragment')
            fh.write('\t'.join(row) + '\n')
    print(f'[OK] Wrote {PA_TSV}')

    # Summary to stdout
    print('\n── Group summary ──────────────────────────────────────────────')
    print(f"{'Group':<6} {'MaxSize(bp)':>12} {'Contigs':>8}  Isolates")
    for glist in group_list[:20]:  # top 20
        gn      = group_name[glist[0]]
        max_sz  = max(meta[c]['size_bp'] for c in glist)
        isos    = sorted({meta[c]['isolate'] for c in glist})
        print(f'{gn:<6} {max_sz:>12,} {len(glist):>8}  {", ".join(isos)}')


if __name__ == '__main__':
    main()
