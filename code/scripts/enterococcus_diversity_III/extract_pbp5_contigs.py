#!/usr/bin/env python3
"""
extract_pbp5_contigs.py
Post-process tblastn results from blast_pbp5_contigs.sh (full-assembly run).

For each sample × assembler, reads the filtered BLAST TSV and the
pre-extracted contig FASTA (both produced on HPC by blast_pbp5_contigs.sh)
and builds a consolidated summary TSV with contig-level metadata.

Inputs (rsynced from HPC):
  analyses/enterococcus_diversity_III/non_circular_pbp5/blast_hits/{tag}_pbp5_filtered.tsv
  analyses/enterococcus_diversity_III/non_circular_pbp5/contigs/{tag}_pbp5_contigs.fasta

Outputs:
  analyses/enterococcus_diversity_III/non_circular_pbp5/summary.tsv
    columns: sample, assembler, contig_id, pident, qcovs, contig_length, hit_start, hit_end

Run locally with biopython env:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/extract_pbp5_contigs.py
"""

import csv
import sys
from pathlib import Path
from Bio import SeqIO

# ── Config ────────────────────────────────────────────────────────────────────
LOCAL_ROOT  = Path('/Users/pardodc/projects/bsi_prediction')
ANA_ROOT    = LOCAL_ROOT / 'analyses/enterococcus_diversity_III'
NCP_ROOT    = ANA_ROOT / 'non_circular_pbp5'
HITS_DIR    = NCP_ROOT / 'blast_hits'
CONTIGS_DIR = NCP_ROOT / 'contigs'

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

# ── Process ────────────────────────────────────────────────────────────────────
summary_rows = []

for m in MANIFEST:
    sample    = m['sample']
    assembler = m['assembler']
    tag       = f'{sample}_{assembler}'

    filtered_tsv = HITS_DIR / f'{tag}_pbp5_filtered.tsv'
    contigs_fasta = CONTIGS_DIR / f'{tag}_pbp5_contigs.fasta'

    if not filtered_tsv.exists():
        print(f'[SKIP] No filtered BLAST TSV: {filtered_tsv}', file=sys.stderr)
        continue

    # Read best hit per contig (highest bitscore)
    best = {}
    with open(filtered_tsv) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 13:
                continue
            try:
                sseqid   = parts[1]
                pident   = float(parts[2])
                bitscore = float(parts[11])
                qcovs    = float(parts[12])
                sstart   = int(parts[8])
                send     = int(parts[9])
            except (ValueError, IndexError):
                continue
            if sseqid not in best or bitscore > best[sseqid]['bitscore']:
                best[sseqid] = {
                    'pident': pident, 'qcovs': qcovs,
                    'sstart': sstart, 'send': send, 'bitscore': bitscore
                }

    if not best:
        print(f'[{tag}] No qualifying BLAST hits')
        continue

    hit_ids = sorted(best.keys())
    print(f'[{tag}] {len(hit_ids)} qualifying hits: {hit_ids}')

    # Load pre-extracted contig sequences (produced on HPC)
    if not contigs_fasta.exists() or contigs_fasta.stat().st_size == 0:
        print(f'[WARN] Contig FASTA missing or empty for {tag}: {contigs_fasta}', file=sys.stderr)
        continue

    seqs = {rec.id: rec for rec in SeqIO.parse(contigs_fasta, 'fasta')}

    for contig_id, h in best.items():
        if contig_id not in seqs:
            print(f'[WARN] Contig {contig_id} not in pre-extracted FASTA for {tag}', file=sys.stderr)
            contig_length = -1
        else:
            contig_length = len(seqs[contig_id].seq)

        summary_rows.append({
            'sample':        sample,
            'assembler':     assembler,
            'contig_id':     contig_id,
            'pident':        h['pident'],
            'qcovs':         h['qcovs'],
            'contig_length': contig_length,
            'hit_start':     h['sstart'],
            'hit_end':       h['send'],
        })

# ── Write summary ─────────────────────────────────────────────────────────────
summary_path = NCP_ROOT / 'summary.tsv'
fields = ['sample', 'assembler', 'contig_id', 'pident', 'qcovs',
          'contig_length', 'hit_start', 'hit_end']
with open(summary_path, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
    wr.writeheader()
    wr.writerows(summary_rows)

print(f'\nWrote {len(summary_rows)} rows to {summary_path}')
if not summary_rows:
    print('NOTE: No non-circular pbp5-containing contigs found in any sample.')


For each sample × assembler, read the BLAST TSV, filter out hits on
contigs already corresponding to known circular chromosomes, and
extract novel contig sequences to FASTA.

Inputs:
  analyses/enterococcus_diversity_III/non_circular_pbp5/blast_hits/*.tsv
  analyses/enterococcus_diversity_III/efaecium/{sample}/{assembler}*linear*.fasta

Outputs:
  analyses/enterococcus_diversity_III/non_circular_pbp5/summary.tsv
    columns: sample, assembler, contig_id, pident, qcovs, contig_length, hit_start, hit_end
  analyses/enterococcus_diversity_III/non_circular_pbp5/contigs/{sample}_{assembler}_pbp5_contigs.fasta
    (absent / empty if no novel hits)

Run locally with biopython env:
  conda activate biopython
  python3 code/scripts/enterococcus_diversity_III/extract_pbp5_contigs.py
"""

import csv
import glob
import sys
from pathlib import Path
from Bio import SeqIO

# ── Config ────────────────────────────────────────────────────────────────────
LOCAL_ROOT = Path('/Users/pardodc/projects/bsi_prediction')
ANA_ROOT   = LOCAL_ROOT / 'analyses/enterococcus_diversity_III'
NCP_ROOT   = ANA_ROOT / 'non_circular_pbp5'
HITS_DIR   = NCP_ROOT / 'blast_hits'
CONTIGS_DIR= NCP_ROOT / 'contigs'
CONTIGS_DIR.mkdir(parents=True, exist_ok=True)

# Minimum thresholds
MIN_PIDENT = 70.0
MIN_QCOVS  = 80.0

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

# ── Process ────────────────────────────────────────────────────────────────────
summary_rows = []

for m in MANIFEST:
    sample   = m['sample']
    assembler = m['assembler']
    tag      = f'{sample}_{assembler}'

    tsv_path = HITS_DIR / f'{tag}_pbp5.tsv'
    if not tsv_path.exists():
        print(f'[SKIP] No BLAST TSV: {tsv_path}', file=sys.stderr)
        continue

    # Read BLAST hits (outfmt 6 with extra cols qcovs)
    hits = []
    with open(tsv_path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 13:
                continue
            try:
                hit = {
                    'qseqid':  parts[0],
                    'sseqid':  parts[1],
                    'pident':  float(parts[2]),
                    'length':  int(parts[3]),
                    'sstart':  int(parts[8]),
                    'send':    int(parts[9]),
                    'evalue':  float(parts[10]),
                    'bitscore':float(parts[11]),
                    'qcovs':   float(parts[12]),
                }
                hits.append(hit)
            except (ValueError, IndexError):
                continue

    # Filter by pident and qcovs
    hits = [h for h in hits if h['pident'] >= MIN_PIDENT and h['qcovs'] >= MIN_QCOVS]

    if not hits:
        print(f'[{tag}] No qualifying BLAST hits')
        continue

    print(f'[{tag}] {len(hits)} qualifying hits: {[h["sseqid"] for h in hits]}')

    # Load the linear FASTA to get contig lengths and sequences
    efaecium_dir = ANA_ROOT / 'efaecium' / sample
    linear_fastas = list(efaecium_dir.glob(f'{assembler}*linear*.fasta'))
    if not linear_fastas:
        print(f'[WARN] No linear FASTA found for {tag}', file=sys.stderr)
        continue
    linear_fasta = linear_fastas[0]

    seqs = SeqIO.to_dict(SeqIO.parse(linear_fasta, 'fasta'))

    novel_records = []
    seen_contigs  = set()
    for h in hits:
        contig_id = h['sseqid']
        if contig_id in seen_contigs:
            continue
        seen_contigs.add(contig_id)

        if contig_id not in seqs:
            print(f'[WARN] Contig {contig_id} not found in {linear_fasta}', file=sys.stderr)
            continue

        rec = seqs[contig_id]
        summary_rows.append({
            'sample':         sample,
            'assembler':      assembler,
            'contig_id':      contig_id,
            'pident':         h['pident'],
            'qcovs':          h['qcovs'],
            'contig_length':  len(rec.seq),
            'hit_start':      h['sstart'],
            'hit_end':        h['send'],
        })
        novel_records.append(rec)

    if novel_records:
        out_fasta = CONTIGS_DIR / f'{tag}_pbp5_contigs.fasta'
        with open(out_fasta, 'w') as fh:
            for rec in novel_records:
                fh.write(f'>{rec.id} {sample} {assembler}\n')
                seq_str = str(rec.seq)
                for i in range(0, len(seq_str), 60):
                    fh.write(seq_str[i:i+60] + '\n')
        print(f'[{tag}] Wrote {len(novel_records)} contigs to {out_fasta}')
    else:
        print(f'[{tag}] No novel contigs to write')

# ── Write summary ─────────────────────────────────────────────────────────────
summary_path = NCP_ROOT / 'summary.tsv'
fields = ['sample','assembler','contig_id','pident','qcovs','contig_length','hit_start','hit_end']
with open(summary_path, 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
    wr.writeheader()
    wr.writerows(summary_rows)

print(f'\nWrote {len(summary_rows)} rows to {summary_path}')
if not summary_rows:
    print('NOTE: No novel pbp5-containing non-circular contigs found in any sample.')
