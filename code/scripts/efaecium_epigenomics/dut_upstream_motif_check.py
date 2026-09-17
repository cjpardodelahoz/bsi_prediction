#!/usr/bin/env python3
"""
Check whether the GACNNNNNGTA motif is present upstream of the DUT gene in:
  1. ST18 strain (1179C_hifiasm_ST18)
  2. All public ST736 genomes (from efaecium_public set)

The DUT gene (deoxyuridine 5'-triphosphate nucleotidohydrolase / dUTPase)
is annotated under various names by Prokka; we match by product name.

Output: TSV with strain, contig, DUT start, DUT end, strand,
        whether GACNNNNNGTA is in the 200bp upstream region (+/- strand).
"""

import sys
import os
import re
import gzip

# ── Configuration ──────────────────────────────────────────────────────────────
PROJECT_ROOT = "/data1/xavierj/carlos/bsi_prediction"

# ST18 paths
ST18_GFF  = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase3/prokka/1179C_hifiasm_ST18/1179C_hifiasm_ST18.gff")
ST18_FNA  = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase3/prokka/1179C_hifiasm_ST18/1179C_hifiasm_ST18.fna")
ST18_NAME = "1179C_ST18"

# Reference ST736 paths (our patient isolate, for comparison)
ST736_GFF = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase3/prokka/1179I_hifiasm_ST736/1179I_hifiasm_ST736.gff")
ST736_FNA = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase3/prokka/1179I_hifiasm_ST736/1179I_hifiasm_ST736.fna")
ST736_NAME = "1179I_ST736"

# Public genomes
MLST_TSV  = os.path.join(PROJECT_ROOT, "analyses/efaecium_public/mlst/efaecium_mlst.tsv")
PUBLIC_PROKKA_DIR = os.path.join(PROJECT_ROOT, "analyses/efaecium_public/prokka")
PUBLIC_GENOME_DIR = os.path.join(PROJECT_ROOT, "analyses/efaecium_public/genomes")

# Motif
FWD_MOTIF = re.compile(r'GAC.{5}GTA', re.IGNORECASE)
REV_MOTIF = re.compile(r'TAC.{5}GTC', re.IGNORECASE)

# DUT gene name patterns to match in Prokka GFF product field
DUT_PATTERNS = [
    re.compile(r'deoxyuridine.*triphosphate', re.IGNORECASE),
    re.compile(r'dUTPase', re.IGNORECASE),
    re.compile(r'nucleotidohydrolase', re.IGNORECASE),
    re.compile(r'D-aminoacyl-tRNA deacylase', re.IGNORECASE),
    re.compile(r'tRNA.*deacylase', re.IGNORECASE),
]

UPSTREAM_BP = 300  # search up to 300 bp upstream


# ── Functions ──────────────────────────────────────────────────────────────────

def read_fasta(fna_path):
    """Return dict of {contig_name: sequence}."""
    seqs = {}
    name = None
    buf = []

    open_fn = gzip.open if fna_path.endswith('.gz') else open

    try:
        with open_fn(fna_path, 'rt') as fh:
            for line in fh:
                line = line.rstrip()
                if line.startswith('>'):
                    if name:
                        seqs[name] = ''.join(buf)
                    name = line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line)
        if name:
            seqs[name] = ''.join(buf)
    except FileNotFoundError:
        pass

    return seqs


def find_dut_in_gff(gff_path):
    """
    Return list of (contig, start_1based, end_1based, strand, product) for DUT-like genes.
    Reads the GFF until ##FASTA section.
    """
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
                if len(parts) < 9:
                    continue
                feature_type = parts[2]
                if feature_type != 'CDS':
                    continue

                contig = parts[0]
                start  = int(parts[3])  # 1-based, inclusive
                end    = int(parts[4])  # 1-based, inclusive
                strand = parts[6]
                attrs  = parts[8]

                # Extract product
                product = ''
                for attr in attrs.split(';'):
                    if attr.startswith('product='):
                        product = attr[len('product='):]
                        break

                for pat in DUT_PATTERNS:
                    if pat.search(product):
                        hits.append((contig, start, end, strand, product))
                        break
    except FileNotFoundError:
        pass

    return hits


def check_upstream_motif(contig, start_1based, end_1based, strand, seqs, upstream_bp=UPSTREAM_BP):
    """
    Extract upstream sequence and search for GACNNNNNGTA / TACNNNNNGTC.

    Returns: (has_fwd_motif, has_rev_motif, upstream_seq, motif_details)
    """
    seq = seqs.get(contig, '')
    if not seq:
        return False, False, '', []

    if strand == '+':
        # upstream = [start-upstream_bp, start-1] (0-based)
        up_end   = start_1based - 1       # 0-based exclusive = 1-based pos before gene start
        up_start = max(0, up_end - upstream_bp)
        upstream_seq = seq[up_start:up_end]

    elif strand == '-':
        # upstream = [end, end+upstream_bp] (0-based); gene goes rightward in complement
        up_start = end_1based             # 0-based = 1-based end (exclusive in 0-based)
        up_end   = min(len(seq), up_start + upstream_bp)
        upstream_seq_raw = seq[up_start:up_end]
        # Reverse complement to get upstream in 5'->3' direction
        comp = str.maketrans('ACGTacgt', 'TGCAtgca')
        upstream_seq = upstream_seq_raw.translate(comp)[::-1]

    else:
        return False, False, '', []

    fwd_hits = list(FWD_MOTIF.finditer(upstream_seq))
    rev_hits = list(REV_MOTIF.finditer(upstream_seq))

    motif_details = []
    for m in fwd_hits:
        dist = len(upstream_seq) - m.end()   # distance from gene start
        motif_details.append(f"FWD:{m.group()}@{dist}bp_upstream")
    for m in rev_hits:
        dist = len(upstream_seq) - m.end()
        motif_details.append(f"REV:{m.group()}@{dist}bp_upstream")

    return bool(fwd_hits), bool(rev_hits), upstream_seq, motif_details


def analyze_strain(name, gff_path, fna_path):
    """Check DUT gene and upstream motif for a single strain."""
    dut_genes = find_dut_in_gff(gff_path)
    seqs = read_fasta(fna_path)

    if not dut_genes:
        return [{
            'strain': name,
            'contig': 'N/A', 'start': 'N/A', 'end': 'N/A', 'strand': 'N/A',
            'product': 'DUT gene NOT FOUND',
            'has_fwd_motif': False, 'has_rev_motif': False, 'motif_details': '',
        }]

    rows = []
    for (contig, start, end, strand, product) in dut_genes:
        has_fwd, has_rev, upstream_seq, details = check_upstream_motif(
            contig, start, end, strand, seqs)
        rows.append({
            'strain': name,
            'contig': contig,
            'start': start,
            'end': end,
            'strand': strand,
            'product': product,
            'has_fwd_motif': has_fwd,
            'has_rev_motif': has_rev,
            'motif_details': '; '.join(details),
        })

    return rows


def get_public_st736_accessions(mlst_tsv, st_target=736):
    """Return list of accession IDs where ST == st_target."""
    accs = []
    try:
        with open(mlst_tsv) as fh:
            for line in fh:
                parts = line.rstrip().split('\t')
                if len(parts) < 3:
                    continue
                acc_raw = parts[0]
                try:
                    st = int(parts[2])
                except ValueError:
                    continue
                if st == st_target:
                    acc = os.path.basename(acc_raw).replace('.fna', '')
                    accs.append(acc)
    except FileNotFoundError:
        pass
    return accs


# ── Main ───────────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    all_rows = []

    # 1. Reference ST736 (our isolate, should have motif — positive control)
    print(f"[1/3] Checking reference ST736 (1179I)...")
    rows = analyze_strain(ST736_NAME, ST736_GFF, ST736_FNA)
    all_rows.extend(rows)
    for r in rows:
        print(f"  DUT: {r['contig']}:{r['start']}-{r['end']} ({r['strand']}) "
              f"| fwd={r['has_fwd_motif']} rev={r['has_rev_motif']} | {r['motif_details'] or 'no motif'}")

    # 2. ST18 (1179C companion isolate)
    print(f"\n[2/3] Checking ST18 (1179C)...")
    rows = analyze_strain(ST18_NAME, ST18_GFF, ST18_FNA)
    all_rows.extend(rows)
    for r in rows:
        print(f"  DUT: {r['contig']}:{r['start']}-{r['end']} ({r['strand']}) "
              f"| fwd={r['has_fwd_motif']} rev={r['has_rev_motif']} | {r['motif_details'] or 'no motif'}")

    # 3. Public ST736 genomes
    print(f"\n[3/3] Checking public ST736 genomes...")
    st736_accs = get_public_st736_accessions(MLST_TSV, st_target=736)
    print(f"  Found {len(st736_accs)} ST736 accessions in MLST file")

    st736_with_motif = 0
    st736_no_motif   = 0
    st736_no_dut     = 0
    st736_missing    = 0

    for acc in st736_accs:
        # Try to find GFF and FNA
        # Common directory layout: prokka/{acc}/{acc}.gff and genomes/{acc}.fna or prokka/{acc}/{acc}.fna
        gff_candidates = [
            os.path.join(PUBLIC_PROKKA_DIR, acc, f"{acc}.gff"),
            os.path.join(PUBLIC_PROKKA_DIR, acc, f"{acc}.gff.gz"),
        ]
        fna_candidates = [
            os.path.join(PUBLIC_PROKKA_DIR, acc, f"{acc}.fna"),
            os.path.join(PUBLIC_GENOME_DIR, f"{acc}.fna"),
            os.path.join(PUBLIC_GENOME_DIR, f"{acc}.fna.gz"),
        ]

        gff_path = next((p for p in gff_candidates if os.path.exists(p)), None)
        fna_path = next((p for p in fna_candidates if os.path.exists(p)), None)

        if gff_path is None or fna_path is None:
            st736_missing += 1
            continue

        rows = analyze_strain(acc, gff_path, fna_path)
        all_rows.extend(rows)

        for r in rows:
            if r['product'] == 'DUT gene NOT FOUND':
                st736_no_dut += 1
            elif r['has_fwd_motif'] or r['has_rev_motif']:
                st736_with_motif += 1
            else:
                st736_no_motif += 1

    print(f"\n  ST736 public genome summary:")
    print(f"    Total accessions:             {len(st736_accs)}")
    print(f"    Missing GFF/FNA:              {st736_missing}")
    print(f"    DUT not found:                {st736_no_dut}")
    print(f"    Has GACNNNNNGTA upstream DUT: {st736_with_motif}")
    print(f"    No motif upstream DUT:        {st736_no_motif}")

    # Write TSV output
    out_tsv = os.path.join(PROJECT_ROOT,
        "analyses/efaecium_epigenomics/phase5/dut_upstream_motif_check.tsv")
    os.makedirs(os.path.dirname(out_tsv), exist_ok=True)

    with open(out_tsv, 'w') as fh:
        cols = ['strain', 'contig', 'start', 'end', 'strand', 'product',
                'has_fwd_motif', 'has_rev_motif', 'motif_details']
        fh.write('\t'.join(cols) + '\n')
        for r in all_rows:
            fh.write('\t'.join(str(r[c]) for c in cols) + '\n')

    print(f"\nOutput written to: {out_tsv}")

    # Print full table for ST18 and ST736 reference
    print("\n=== Detail for reference strains ===")
    for r in all_rows[:4]:
        if r['strain'] in (ST736_NAME, ST18_NAME):
            print(f"  {r['strain']}: {r['product']}")
            print(f"    Location: {r['contig']}:{r['start']}-{r['end']} ({r['strand']})")
            print(f"    FWD motif: {r['has_fwd_motif']}  REV motif: {r['has_rev_motif']}")
            print(f"    Details: {r['motif_details'] or 'none'}")
