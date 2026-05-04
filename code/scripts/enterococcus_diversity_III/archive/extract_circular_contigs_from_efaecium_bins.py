# SUPERSEDED — 2025. This script extracted circular contigs >= 2 Mb from VAMB
# bin FASTAs (efaecium_extract_from_kraken.sh output). It was replaced by
# extract_all_circular_contigs.py after GTDB-Tk confirmed bin-level contamination
# in the 1044E myloasm assembly. The new script reads raw assembly FASTAs directly.
# See: code/scripts/enterococcus_diversity_III/extract_all_circular_contigs.py

from pathlib import Path
import re

ROOT = Path('/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III/efaecium')
MIN_CIRCULAR_BP = 2_000_000


def parse_bin_file_metadata(path: Path):
    # Expected stem format: {assembler}_bin{bin_id}_efaecium
    m = re.match(r'(.+)_bin(\d+)_efaecium$', path.stem)
    if not m:
        return None, None
    return m.group(1), m.group(2)


def is_circular(assembler: str, header: str) -> bool:
    if assembler == 'hifiasm_meta':
        contig_id = header[1:].strip().split()[0]
        return contig_id.endswith('c')
    return 'circular-yes' in header


def safe_contig_id(header: str) -> str:
    contig_id = header[1:].strip().split()[0]
    return re.sub(r'[^A-Za-z0-9._-]+', '_', contig_id)


def write_record(out_path: Path, header: str, seq_lines):
    with out_path.open('w') as out:
        out.write(header + '\n')
        out.write(''.join(seq_lines))


def seq_len_bp(seq_lines) -> int:
    return sum(len(line.strip()) for line in seq_lines)


def main():
    bin_fastas = sorted(ROOT.glob('*/*_bin*_efaecium.fasta'))
    summary = []

    for fasta in bin_fastas:
        sample_dir = fasta.parent
        sample = sample_dir.name
        assembler, bin_id = parse_bin_file_metadata(fasta)
        if assembler is None:
            continue

        out_dir = sample_dir / 'circular_contigs'
        out_dir.mkdir(parents=True, exist_ok=True)

        written = 0
        with fasta.open() as fh:
            header = None
            seq_lines = []

            def flush_record(h, seq):
                nonlocal written
                if h is None:
                    return
                if not is_circular(assembler, h):
                    return
                if seq_len_bp(seq) < MIN_CIRCULAR_BP:
                    return

                out_name = (
                    f'{assembler}_bin{bin_id}_circular_'
                    f'{safe_contig_id(h)}.fasta'
                )
                write_record(out_dir / out_name, h, seq)
                written += 1

            for line in fh:
                if line.startswith('>'):
                    flush_record(header, seq_lines)
                    header = line.rstrip('\n')
                    seq_lines = []
                else:
                    seq_lines.append(line)

            flush_record(header, seq_lines)

        summary.append((sample, assembler, bin_id, written))

    for sample, assembler, bin_id, count in summary:
        print(
            f'{sample}\t{assembler}\tbin{bin_id}\t{count}\t'
            f'circular_contigs_ge_{MIN_CIRCULAR_BP}'
        )


if __name__ == '__main__':
    main()
