#!/usr/bin/env python3
"""
extract_all_circular_contigs.py
Extract all circular contigs >= 2 Mb from all patient-sample assemblies.

Reads raw assembly FASTAs (not bin FASTAs) to avoid bin-contamination artifacts.
Writes one FASTA per circular contig and a provenance manifest TSV.

Circularity detection:
  hifiasm_meta  — contig ID ends with 'c'  (e.g. s0.ctg000001c)
  myloasm       — 'circular-yes' present anywhere in the header line

Input:
  analyses/enterococcus_diversity_III/assembly/{assembler}/{sample}/
    asm.p_ctg.fasta      (hifiasm_meta)
    assembly_primary.fa  (myloasm)

Output:
  analyses/enterococcus_diversity_III/all_circular_contigs/
    {sample}/{assembler}_{safe_contig_id}.fasta  (one file per contig)
    circular_manifest.tsv  (sample, assembler, contig_id, length_bp, filename)
"""

from pathlib import Path
import re

ROOT = Path('/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III')
MIN_CIRCULAR_BP = 2_000_000
SAMPLES = ['1179C', '1179I', '1044E', '1044N']
ASSEMBLERS = {
    'hifiasm_meta': 'asm.p_ctg.fasta',
    'myloasm': 'assembly_primary.fa',
}


def is_circular(assembler: str, header: str) -> bool:
    contig_id = header[1:].strip().split()[0]
    if assembler == 'hifiasm_meta':
        return contig_id.endswith('c')
    return 'circular-yes' in header


def safe_id(header: str) -> str:
    contig_id = header[1:].strip().split()[0]
    return re.sub(r'[^A-Za-z0-9._-]+', '_', contig_id)


def seq_len(seq_lines: list) -> int:
    return sum(len(line.strip()) for line in seq_lines)


def main():
    out_root = ROOT / 'all_circular_contigs'
    manifest_rows = []

    for sample in SAMPLES:
        for assembler, fname in ASSEMBLERS.items():
            fasta = ROOT / 'assembly' / assembler / sample / fname
            if not fasta.exists():
                print(f'[WARN] Not found: {fasta}')
                continue

            out_dir = out_root / sample
            out_dir.mkdir(parents=True, exist_ok=True)

            header = None
            seq_lines: list = []

            def flush(h, seq):
                if h is None:
                    return
                if not is_circular(assembler, h):
                    return
                length = seq_len(seq)
                if length < MIN_CIRCULAR_BP:
                    return
                sid = safe_id(h)
                fname_out = f'{assembler}_{sid}.fasta'
                out_path = out_dir / fname_out
                with out_path.open('w') as fo:
                    fo.write(h + '\n')
                    fo.write(''.join(seq))
                manifest_rows.append((sample, assembler, sid, length, fname_out))
                print(f'  {sample}/{assembler}/{sid}  {length:,} bp')

            with fasta.open() as fh:
                for line in fh:
                    if line.startswith('>'):
                        flush(header, seq_lines)
                        header = line.rstrip('\n')
                        seq_lines = []
                    else:
                        seq_lines.append(line)
                flush(header, seq_lines)

    # Write manifest
    manifest_path = out_root / 'circular_manifest.tsv'
    with manifest_path.open('w') as mf:
        mf.write('sample\tassembler\tcontig_id\tlength_bp\tfilename\n')
        for row in manifest_rows:
            mf.write('\t'.join(str(x) for x in row) + '\n')

    print(f'\nTotal circular contigs >= {MIN_CIRCULAR_BP:,} bp: {len(manifest_rows)}')
    print(f'Manifest: {manifest_path}')


if __name__ == '__main__':
    main()
