#!/usr/bin/env python3
"""
Check how conserved the GACNNNNNGTA motif is upstream of DUT-family genes
across ALL 1,910 public E. faecium genomes in the efaecium_public collection.

Output: analyses/efaecium_epigenomics/phase5/dut_motif_all_public.tsv
        + per-ST summary printed to stdout.

Depends on: analyses/efaecium_public/prokka/{acc}/{acc}.gff
                                                    /{acc}.fna
            analyses/efaecium_public/mlst/efaecium_mlst.tsv  (for ST annotation)
"""

import os
import re
import gzip
from collections import defaultdict

# ── Configuration ──────────────────────────────────────────────────────────────
PROJECT_ROOT     = "/data1/xavierj/carlos/bsi_prediction"
PUBLIC_PROKKA_DIR = os.path.join(PROJECT_ROOT, "analyses/efaecium_public/prokka")
MLST_TSV         = os.path.join(PROJECT_ROOT, "analyses/efaecium_public/mlst/efaecium_mlst.tsv")
OUT_TSV          = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase5/dut_motif_all_public.tsv")

FWD_MOTIF = re.compile(r'GAC.{5}GTA', re.IGNORECASE)
REV_MOTIF = re.compile(r'TAC.{5}GTC', re.IGNORECASE)
UPSTREAM_BP = 300

DUT_PATTERNS = [
    re.compile(r'deoxyuridine.*triphosphate', re.IGNORECASE),
    re.compile(r'dUTPase', re.IGNORECASE),
    re.compile(r'nucleotidohydrolase', re.IGNORECASE),
    re.compile(r'D-aminoacyl-tRNA deacylase', re.IGNORECASE),
    re.compile(r'tRNA.*deacylase', re.IGNORECASE),
]


# ── Helpers ────────────────────────────────────────────────────────────────────

def read_mlst(mlst_tsv):
    """Return {accession: ST_string} from MLST TSV."""
    st_map = {}
    try:
        with open(mlst_tsv) as fh:
            for line in fh:
                parts = line.rstrip().split('\t')
                if len(parts) < 3:
                    continue
                acc = os.path.basename(parts[0]).replace('.fna', '').replace('.fna.gz', '')
                st_map[acc] = parts[2]
    except FileNotFoundError:
        pass
    return st_map


def read_fasta(fna_path):
    seqs = {}
    name = None
    buf  = []
    open_fn = gzip.open if fna_path.endswith('.gz') else open
    try:
        with open_fn(fna_path, 'rt') as fh:
            for line in fh:
                line = line.rstrip()
                if line.startswith('>'):
                    if name:
                        seqs[name] = ''.join(buf)
                    name = line[1:].split()[0]
                    buf  = []
                else:
                    buf.append(line)
        if name:
            seqs[name] = ''.join(buf)
    except (FileNotFoundError, EOFError):
        pass
    return seqs


def find_dut_in_gff(gff_path):
    hits = []
    open_fn = gzip.open if gff_path.endswith('.gz') else open
    try:
        with open_fn(gff_path, 'rt') as fh:
            for line in fh:
                if line.startswith('##FASTA'):
                    break
                if line.startswith('#'):
                    continue
                parts = line.rstrip().split('\t')
                if len(parts) < 9 or parts[2] != 'CDS':
                    continue
                attrs = parts[8]
                product = ''
                for attr in attrs.split(';'):
                    if attr.startswith('product='):
                        product = attr[len('product='):]
                        break
                for pat in DUT_PATTERNS:
                    if pat.search(product):
                        hits.append((parts[0], int(parts[3]), int(parts[4]),
                                     parts[6], product))
                        break
    except (FileNotFoundError, EOFError):
        pass
    return hits


def check_upstream_motif(contig, start_1based, end_1based, strand, seqs):
    seq = seqs.get(contig, '')
    if not seq:
        return False, False, []

    if strand == '+':
        up_end   = start_1based - 1
        up_start = max(0, up_end - UPSTREAM_BP)
        upstream = seq[up_start:up_end]
    elif strand == '-':
        up_start = end_1based
        up_end   = min(len(seq), up_start + UPSTREAM_BP)
        raw = seq[up_start:up_end]
        comp = str.maketrans('ACGTacgt', 'TGCAtgca')
        upstream = raw.translate(comp)[::-1]
    else:
        return False, False, []

    fwd = list(FWD_MOTIF.finditer(upstream))
    rev = list(REV_MOTIF.finditer(upstream))

    details = []
    for m in fwd:
        dist = len(upstream) - m.end()
        details.append(f"FWD:{m.group()}@{dist}bp")
    for m in rev:
        dist = len(upstream) - m.end()
        details.append(f"REV:{m.group()}@{dist}bp")

    return bool(fwd), bool(rev), details


# ── Main ───────────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    st_map = read_mlst(MLST_TSV)
    print(f"Loaded ST annotations for {len(st_map)} accessions.")

    # Discover all accessions (all subdirs in prokka dir)
    all_accs = sorted([
        d for d in os.listdir(PUBLIC_PROKKA_DIR)
        if os.path.isdir(os.path.join(PUBLIC_PROKKA_DIR, d))
    ])
    print(f"Found {len(all_accs)} prokka directories to check.\n")

    rows = []
    n_no_gff = 0
    n_no_dut = 0
    n_with_motif = 0
    n_without_motif = 0
    st_counts = defaultdict(lambda: {'with': 0, 'without': 0, 'no_dut': 0})

    for i, acc in enumerate(all_accs):
        if (i + 1) % 100 == 0:
            print(f"  [{i+1}/{len(all_accs)}] processed...", flush=True)

        gff = os.path.join(PUBLIC_PROKKA_DIR, acc, f"{acc}.gff")
        fna = os.path.join(PUBLIC_PROKKA_DIR, acc, f"{acc}.fna")
        if not os.path.exists(gff) or not os.path.exists(fna):
            n_no_gff += 1
            continue

        st = st_map.get(acc, 'unknown')
        dut_genes = find_dut_in_gff(gff)

        if not dut_genes:
            n_no_dut += 1
            st_counts[st]['no_dut'] += 1
            rows.append({'acc': acc, 'st': st,
                         'contig': 'N/A', 'start': 'N/A', 'end': 'N/A', 'strand': 'N/A',
                         'product': 'DUT_NOT_FOUND',
                         'has_fwd': False, 'has_rev': False, 'details': ''})
            continue

        seqs = read_fasta(fna)
        genome_has_motif = False

        for (contig, start, end, strand, product) in dut_genes:
            has_fwd, has_rev, details = check_upstream_motif(contig, start, end, strand, seqs)
            rows.append({'acc': acc, 'st': st,
                         'contig': contig, 'start': start, 'end': end, 'strand': strand,
                         'product': product,
                         'has_fwd': has_fwd, 'has_rev': has_rev,
                         'details': '; '.join(details)})
            if has_fwd or has_rev:
                genome_has_motif = True

        if genome_has_motif:
            n_with_motif += 1
            st_counts[st]['with'] += 1
        else:
            n_without_motif += 1
            st_counts[st]['without'] += 1

    # Write TSV
    os.makedirs(os.path.dirname(OUT_TSV), exist_ok=True)
    with open(OUT_TSV, 'w') as fh:
        fh.write('\t'.join(['accession', 'ST', 'contig', 'start', 'end', 'strand',
                             'product', 'has_fwd_motif', 'has_rev_motif', 'motif_details']) + '\n')
        for r in rows:
            fh.write('\t'.join([
                r['acc'], r['st'], str(r['contig']), str(r['start']), str(r['end']),
                str(r['strand']), r['product'],
                str(r['has_fwd']), str(r['has_rev']), r['details']
            ]) + '\n')

    print(f"\n{'='*60}")
    print(f"SUMMARY — GACNNNNNGTA upstream of DUT across {len(all_accs)} public genomes")
    print(f"{'='*60}")
    print(f"  Missing GFF/FNA:       {n_no_gff}")
    print(f"  DUT gene not found:    {n_no_dut}")
    print(f"  With motif (≥1 DUT):   {n_with_motif}")
    print(f"  Without motif:         {n_without_motif}")
    total_with_dut = n_with_motif + n_without_motif
    if total_with_dut > 0:
        print(f"  Prevalence:            {100*n_with_motif/total_with_dut:.1f}% ({n_with_motif}/{total_with_dut})")

    # Top STs with most genomes having the motif
    print(f"\nTop STs by motif presence (≥5 genomes with DUT):")
    st_summary = []
    for st, counts in st_counts.items():
        total = counts['with'] + counts['without']
        if total >= 5:
            st_summary.append((st, counts['with'], total,
                                100*counts['with']/total if total else 0))
    st_summary.sort(key=lambda x: -x[1])
    for st, w, tot, pct in st_summary[:30]:
        print(f"  ST{st:>6}: {w:>4}/{tot:>4} ({pct:5.1f}%)")

    print(f"\nOutput written to: {OUT_TSV}")
