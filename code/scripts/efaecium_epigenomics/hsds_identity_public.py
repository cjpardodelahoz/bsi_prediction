#!/usr/bin/env python3
"""
Estimate prevalence of the GACNNNNNGTA-specific Type I MTase across
all 1,910 public E. faecium genomes by comparing HsdS (specificity subunit)
protein sequences to the ST736 reference HsdS.

Strategy:
  1. Extract the HsdS protein from 1179I_hifiasm_ST736 prokka annotation
     (the gene annotated as RM__Type_I_S_51 / RM__Type_I_S_01 by DefenseFinder)
  2. For all 1,910 public genomes that have a DefenseFinder RM_Type_I S-subunit hit,
     extract that protein from the prokka FAA file
  3. Compute global identity between each public HsdS and the ST736 reference HsdS
     using pairwise alignment (Biopython)
  4. Report distribution of identities and threshold for "same specificity" (>70%)

Output: analyses/efaecium_epigenomics/phase5/hsds_identity_all_public.tsv
"""

import os
import re
from collections import defaultdict

PROJECT_ROOT   = "/data1/xavierj/carlos/bsi_prediction"
PROKKA_REF_DIR = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase3/prokka/1179I_hifiasm_ST736")
REF_GFF = os.path.join(PROKKA_REF_DIR, "1179I_hifiasm_ST736.gff")
REF_FAA = os.path.join(PROKKA_REF_DIR, "1179I_hifiasm_ST736.faa")
DF_DIR  = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase4/defensefinder")
PUBLIC_PROKKA = os.path.join(PROJECT_ROOT, "analyses/efaecium_public/prokka")
MLST_TSV = os.path.join(PROJECT_ROOT, "analyses/efaecium_public/mlst/efaecium_mlst.tsv")
OUT_TSV  = os.path.join(PROJECT_ROOT,
    "analyses/efaecium_epigenomics/phase5/hsds_identity_all_public.tsv")


def read_faa(faa_path):
    """Return dict {gene_id: protein_sequence}."""
    seqs = {}
    name = None
    buf  = []
    try:
        with open(faa_path) as fh:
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
    except FileNotFoundError:
        pass
    return seqs


def read_mlst(mlst_tsv):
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


def get_hsds_gene_id_from_df(df_dir, acc):
    """Find the HsdS gene ID in DefenseFinder genes file for this accession."""
    genes_file = os.path.join(df_dir, acc, f"{acc}_defense_finder_genes.tsv")
    try:
        with open(genes_file) as fh:
            for line in fh:
                if 'RM__Type_I_S_' in line:
                    parts = line.split('\t')
                    if len(parts) > 1:
                        return parts[1]  # hit_id column = gene ID
    except FileNotFoundError:
        pass
    return None


def global_identity_pairwise(query_seq, subject_seq):
    """
    Compute pairwise sequence identity using difflib SequenceMatcher —
    no external tools needed. Returns (identity_pct, aln_len, query_cov).
    identity_pct = 100 * matched_chars / longer_sequence_length (global identity).
    """
    from difflib import SequenceMatcher
    sm = SequenceMatcher(None, query_seq, subject_seq, autojunk=False)
    matches = sum(b.size for b in sm.get_matching_blocks())
    pident  = 100.0 * matches / max(len(query_seq), len(subject_seq))
    qcov    = 100.0 * matches / len(query_seq) if query_seq else 0.0
    alen    = max(len(query_seq), len(subject_seq))
    return pident, alen, qcov


def main():
    # ── 1. Get reference ST736 HsdS ──────────────────────────────────────────
    # Find HsdS gene ID in 1179I DefenseFinder output
    ref_acc = None
    ref_hsds_id = None
    for acc_dir in os.listdir(DF_DIR):
        genes_f = os.path.join(DF_DIR, acc_dir, f"{acc_dir}_defense_finder_genes.tsv")
        if not os.path.exists(genes_f):
            continue
        with open(genes_f) as fh:
            for line in fh:
                if 'RM__Type_I_S_51' in line:
                    parts = line.split('\t')
                    if len(parts) > 1:
                        # Check if this is from an ST736 genome
                        st_map = read_mlst(MLST_TSV)
                        st = st_map.get(acc_dir, 'unknown')
                        if st == '736':
                            ref_acc = acc_dir
                            ref_hsds_id = parts[1]
                            break
            if ref_acc:
                break

    # Fallback: use the patient 1179I prokka annotation directly
    # The HsdS is the specificity subunit annotated by Prokka
    # Search by product name in prokka GFF
    if not ref_hsds_id:
        print("Searching patient 1179I prokka for Type I RM HsdS...")
        try:
            with open(REF_GFF) as fh:
                for line in fh:
                    if line.startswith('##FASTA'):
                        break
                    if '\tCDS\t' not in line:
                        continue
                    if re.search(r'type.*I.*specificity|HsdS|restriction.*specificity', line, re.I):
                        m = re.search(r'ID=([^;]+)', line)
                        if m:
                            ref_hsds_id = m.group(1)
                            print(f"  Found by product: {ref_hsds_id}")
                            break
        except FileNotFoundError:
            pass

    # Get ref HsdS sequence from prokka FAA
    ref_seqs = read_faa(REF_FAA)
    ref_hsds_seq = None
    for gene_id, seq in ref_seqs.items():
        if ref_hsds_id and ref_hsds_id in gene_id:
            ref_hsds_seq = seq
            break

    # If still not found, use DefenseFinder-identified gene from a known ST736 public genome
    if not ref_hsds_seq and ref_acc:
        pub_faa = os.path.join(PUBLIC_PROKKA, ref_acc, f"{ref_acc}.faa")
        pub_seqs = read_faa(pub_faa)
        ref_hsds_seq = pub_seqs.get(ref_hsds_id)

    if not ref_hsds_seq:
        print("ERROR: Could not locate reference HsdS sequence. Exiting.")
        return

    print(f"Reference HsdS (ST736, len={len(ref_hsds_seq)} aa): {ref_hsds_id or 'from 1179I prokka'}")
    print(f"First 30 aa: {ref_hsds_seq[:30]}")

    # ── 2. Iterate all public genomes with S-unit RM ──────────────────────────
    st_map = read_mlst(MLST_TSV)
    rows = []
    n_no_df   = 0
    n_no_rm   = 0
    n_no_seq  = 0
    n_blastp  = 0

    all_accs = sorted(os.listdir(DF_DIR))
    print(f"\nScanning {len(all_accs)} DefenseFinder result directories...")

    for i, acc in enumerate(all_accs):
        if (i + 1) % 100 == 0:
            print(f"  [{i+1}/{len(all_accs)}]", flush=True)

        hsds_id = get_hsds_gene_id_from_df(DF_DIR, acc)
        if not hsds_id:
            n_no_rm += 1
            continue

        # Get protein sequence
        faa_path = os.path.join(PUBLIC_PROKKA, acc, f"{acc}.faa")
        seqs = read_faa(faa_path)
        subj_seq = seqs.get(hsds_id)
        if not subj_seq:
            n_no_seq += 1
            continue

        # Pairwise global alignment
        result = global_identity_pairwise(ref_hsds_seq, subj_seq)
        n_blastp += 1

        st = st_map.get(acc, 'unknown')
        pident, alen, qcov = result

        rows.append({
            'acc': acc, 'st': st,
            'hsds_id': hsds_id,
            'pident': pident, 'alen': alen, 'qcov': qcov,
            'len_subject': len(subj_seq),
        })

    # ── 3. Write output ────────────────────────────────────────────────────────
    os.makedirs(os.path.dirname(OUT_TSV), exist_ok=True)
    with open(OUT_TSV, 'w') as fh:
        fh.write('\t'.join(['accession','ST','hsds_gene_id','pident','aln_len',
                             'query_cov','subject_len']) + '\n')
        for r in rows:
            fh.write('\t'.join([r['acc'], r['st'], r['hsds_id'],
                                 f"{r['pident']:.1f}", str(r['alen']),
                                 f"{r['qcov']:.1f}", str(r['len_subject'])]) + '\n')

    # ── 4. Summary ────────────────────────────────────────────────────────────
    print(f"\n{'='*60}")
    print(f"SUMMARY — HsdS identity to ST736 GACNNNNNGTA MTase")
    print(f"{'='*60}")
    print(f"  Genomes with no RM Type I S-subunit: {n_no_rm}")
    print(f"  Genomes with S-subunit but no FAA:   {n_no_seq}")
    print(f"  Genomes compared (BLASTP):           {n_blastp}")

    thresholds = [90, 80, 70, 60, 50, 40, 30]
    for t in thresholds:
        n_above = sum(1 for r in rows if r['pident'] >= t)
        print(f"  Identity >= {t}%: {n_above:5d}  ({100*n_above/len(all_accs):.1f}% of all genomes)")

    # Distribution histogram
    print(f"\nIdentity distribution (all {len(rows)} compared genomes):")
    bins = list(range(0, 101, 10))
    for lo, hi in zip(bins[:-1], bins[1:]):
        n = sum(1 for r in rows if lo <= r['pident'] < hi)
        bar = '#' * (n // 5)
        print(f"  [{lo:3d}-{hi:3d}%): {n:5d}  {bar}")

    # Per-ST breakdown at >70%
    st_counts = defaultdict(lambda: {'above70': 0, 'total': 0})
    for r in rows:
        st_counts[r['st']]['total'] += 1
        if r['pident'] >= 70:
            st_counts[r['st']]['above70'] += 1

    print(f"\nTop STs with HsdS >= 70% identity to ST736 (>=3 genomes):")
    st_list = [(st, d['above70'], d['total']) for st, d in st_counts.items()
               if d['total'] >= 3]
    st_list.sort(key=lambda x: -x[1])
    for st, n70, ntot in st_list[:25]:
        pct = 100 * n70 / ntot if ntot else 0
        print(f"  ST{st:>6}: {n70:>4}/{ntot:>4} ({pct:5.1f}%)")

    print(f"\nOutput: {OUT_TSV}")

    # Per-ST breakdown at >70%
    st_counts = defaultdict(lambda: {'above70': 0, 'total': 0})
    for r in rows:
        st_counts[r['st']]['total'] += 1
        if r['pident'] >= 70:
            st_counts[r['st']]['above70'] += 1

    print(f"\nTop STs with HsdS >= 70% identity to ST736 (>=3 genomes):")
    st_list = [(st, d['above70'], d['total']) for st, d in st_counts.items()
               if d['total'] >= 3]
    st_list.sort(key=lambda x: -x[1])
    for st, n70, ntot in st_list[:25]:
        pct = 100 * n70 / ntot if ntot else 0
        print(f"  ST{st:>6}: {n70:>4}/{ntot:>4} ({pct:5.1f}%)")

    print(f"\nOutput: {OUT_TSV}")


if __name__ == '__main__':
    main()
