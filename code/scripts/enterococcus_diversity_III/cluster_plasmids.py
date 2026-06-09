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
      AND F is NOT assembled as a circular contig (topology: circular)
      (Topology source: Plasmidsaurus prepolished-assembly-info.yaml)

Inputs (rsync from HPC after blastn_plasmids.sh completes):
  analyses/enterococcus_diversity_III/plasmid_clustering/blastn_all_vs_all.tsv
  analyses/enterococcus_diversity_III/plasmid_clustering/contig_metadata.tsv
  data/reads/fefe_1179/NM3M2L_results/NM3M2L_*/NM3M2L_*_prepolished-assembly-info.yaml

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
import glob
import sys
import yaml
from collections import defaultdict
from pathlib import Path

# ── Config ────────────────────────────────────────────────────────────────────
LOCAL_ROOT  = Path('/Users/pardodc/projects/bsi_prediction')
CLUST_DIR   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III/plasmid_clustering'
BLAST_TSV   = CLUST_DIR / 'blastn_all_vs_all.tsv'
META_TSV    = CLUST_DIR / 'contig_metadata.tsv'
GROUPS_TSV  = CLUST_DIR / 'plasmid_groups.tsv'
PA_TSV      = CLUST_DIR / 'plasmid_presence_absence.tsv'
YAML_GLOB   = str(LOCAL_ROOT / 'data/reads/fefe_1179/NM3M2L_results/NM3M2L_*/*_prepolished-assembly-info.yaml')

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


# ── Load topology from Plasmidsaurus YAML ────────────────────────────────────
def load_plasmidsaurus_topology(yaml_glob):
    """
    Parse Plasmidsaurus prepolished-assembly-info.yaml files.
    Returns {(isolate, size_bp): topology_str} for single-unitig clusters.
    Topology values: 'circular', 'linear-open-open', 'fragmented', 'unknown'.

    Matching strategy: for each YAML cluster with exactly 1 unitig, map
    (isolate, cluster_length) -> topology.  Multi-unitig clusters correspond
    to fragmented assemblies whose individual contigs cannot be reliably
    annotated from the YAML alone; those get 'fragmented'.
    """
    # Map chromosome size -> isolate name (populated from first-contig sizes)
    chr_to_iso = {
        2817804: 'cp18', 2819361: 'cp19', 2816019: 'cp20',
        2774626: 'cp21', 2834313: 'cp23',
        3006994: 'cp30', 2965969: 'cp31', 2945389: 'cp32', 2965970: 'cp33',
    }

    topo = {}  # (isolate, size_bp) -> topology_str
    for path in sorted(glob.glob(yaml_glob)):
        with open(path) as fh:
            d = yaml.safe_load(fh)
        clusters = d.get('consensus_assembly_clusters', [])
        if not clusters:
            continue
        chr_len = clusters[0]['length']
        iso = chr_to_iso.get(chr_len)
        if iso is None:
            continue  # sample not in our 9 complete isolates
        for cl in clusters[1:]:  # skip the chromosome (first entry)
            if cl.get('unitigs', 0) == 1:
                topo[(iso, cl['length'])] = cl.get('topology', 'unknown')
            else:
                # Multi-unitig cluster: mark all known Prokka contig sizes
                # within this isolate as 'fragmented' via a sentinel
                topo[(iso, cl['length'])] = 'fragmented-cluster'
    return topo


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

    # Load Plasmidsaurus topology so circular contigs are never called fragments
    print('[INFO] Loading Plasmidsaurus assembly topology...')
    topo_map = load_plasmidsaurus_topology(YAML_GLOB)
    # Annotate each contig with its assembler topology
    for cid, d in meta.items():
        key = (d['isolate'], d['size_bp'])
        d['topology'] = topo_map.get(key, 'unknown')
    n_circ = sum(1 for d in meta.values() if d['topology'] == 'circular')
    n_unk  = sum(1 for d in meta.values() if d['topology'] == 'unknown')
    print(f'[INFO]   {n_circ} circular contigs, {n_unk} unresolved (will not be auto-fragments)')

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
    # CRITICAL: circular contigs are NEVER flagged as fragments — a contig that
    # the assembler closed into a complete circle is an autonomous replicon, not
    # a broken piece of another plasmid.  Only contigs with topology 'unknown',
    # 'linear-open-open', or 'fragmented-cluster' are candidates.
    frag_of = {}   # contig_id -> parent_contig_id (if fragment)
    for (q, s), d in pairs.items():
        if q in frag_of:
            continue  # already flagged
        if meta[q]['topology'] == 'circular':
            continue  # circular contig: autonomous replicon, not a fragment
        if group_name.get(q) != group_name.get(s):
            continue  # different groups
        ql = meta[q]['size_bp']
        sl = meta[s]['size_bp']
        if sl < FRAG_SIZE_RATIO * ql:
            continue  # s is not large enough to be the parent
        if d['qcov'] >= FRAG_COV_THRESH:
            frag_of[q] = s

    print(f'[INFO]   {len(frag_of)} contigs flagged as fragments (circular contigs excluded)')

    # Write plasmid_groups.tsv
    with open(GROUPS_TSV, 'w') as fh:
        fh.write('contig_id\tisolate\tsize_bp\tgroup\ttopology\tis_fragment\tfragment_of\n')
        for glist in group_list:
            for cid in sorted(glist):
                iso   = meta[cid]['isolate']
                size  = meta[cid]['size_bp']
                gn    = group_name[cid]
                topo  = meta[cid]['topology']
                is_f  = cid in frag_of
                parent = frag_of.get(cid, '')
                fh.write(f'{cid}\t{iso}\t{size}\t{gn}\t{topo}\t{is_f}\t{parent}\n')
    print(f'[OK] Wrote {GROUPS_TSV}')

    # Write presence/absence matrix
    # G01 is split into G01-L (backbone, > 100 kb) and G01-S (mini-plasmid, <= 100 kb circular)
    # Other groups are written as single rows.
    # Values: present | absent   (fragments count toward the group they belong to)
    G01_LARGE_THRESHOLD = 100_000   # bp — splits G01-L from G01-S

    def pa_row(contig_list, row_label, g_size, eligible_fn):
        """Build one PA row. eligible_fn(cid) -> bool selects which contigs count."""
        row = [row_label, str(g_size), str(len(contig_list))]
        for iso in ISOLATES:
            iso_eligible = [c for c in contig_list
                            if meta[c]['isolate'] == iso and eligible_fn(c)]
            if not iso_eligible:
                row.append('absent')
            else:
                # present if any eligible contig is NOT a fragment (or IS circular)
                if any(c not in frag_of or meta[c]['topology'] == 'circular'
                       for c in iso_eligible):
                    row.append('present')
                else:
                    row.append('fragment')
        return row

    with open(PA_TSV, 'w') as fh:
        header = ['group', 'group_size_bp', 'n_contigs'] + ISOLATES
        fh.write('\t'.join(header) + '\n')
        for glist in group_list:
            gn     = group_name[glist[0]]
            g_size = sum(meta[c]['size_bp'] for c in glist)
            if gn == 'G01':
                # Split into G01-L and G01-S
                l_contigs = [c for c in glist if meta[c]['size_bp'] > G01_LARGE_THRESHOLD]
                s_contigs = [c for c in glist
                             if meta[c]['size_bp'] <= G01_LARGE_THRESHOLD
                             and meta[c]['topology'] == 'circular']
                fh.write('\t'.join(pa_row(glist, 'G01-L',
                                          sum(meta[c]['size_bp'] for c in l_contigs),
                                          lambda c: meta[c]['size_bp'] > G01_LARGE_THRESHOLD)) + '\n')
                fh.write('\t'.join(pa_row(glist, 'G01-S',
                                          sum(meta[c]['size_bp'] for c in s_contigs),
                                          lambda c: (meta[c]['size_bp'] <= G01_LARGE_THRESHOLD
                                                     and meta[c]['topology'] == 'circular'))) + '\n')
            else:
                n_contigs = len(glist)
                row = [gn, str(g_size), str(n_contigs)]
                for iso in ISOLATES:
                    iso_contigs = [c for c in glist if meta[c]['isolate'] == iso]
                    if not iso_contigs:
                        row.append('absent')
                    elif any(c not in frag_of or meta[c]['topology'] == 'circular'
                             for c in iso_contigs):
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
