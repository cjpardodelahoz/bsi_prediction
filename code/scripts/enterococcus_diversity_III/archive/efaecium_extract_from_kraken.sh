#!/bin/bash
#
# SUPERSEDED — 2025. This script extracted E. faecium bin FASTAs + Kraken2 unbinned
# clade contigs using VAMB bins as the primary sorting unit. It was replaced by
# sort_efaecium_contigs.sh after GTDB-Tk revealed that VAMB bin1 (1044E/myloasm)
# contained 5 mis-binned non-E. faecium chromosomes (Lachnospiraceae/Eubacteriaceae).
# The new workflow operates directly on raw assembly contigs (bin-free).
# See: code/scripts/enterococcus_diversity_III/sort_efaecium_contigs.sh
#
#SBATCH --job-name=efaecium_extract
#SBATCH --output=log/enterococcus_diversity_III/efaecium_extract_%j.out
#SBATCH --error=log/enterococcus_diversity_III/efaecium_extract_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

python - <<'PY'
from pathlib import Path
import csv
import gzip

root = Path('/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III')
samples = ['1179C', '1179I', '1044E', '1044N']
assemblers = ['hifiasm_meta', 'myloasm']

# Refresh E. faecium bin FASTAs into analyses/.../efaecium/{sample}
for sample in samples:
    outdir = root / 'efaecium' / sample
    outdir.mkdir(parents=True, exist_ok=True)
    for assembler in assemblers:
        gtdb = root / 'binning' / 'gtdb' / assembler / sample / 'classify' / 'gtdbtk.bac120.summary.tsv'
        bins_dir = root / 'binning' / 'vamb' / assembler / sample / 'bins'
        if not gtdb.exists():
            continue
        with gtdb.open() as fh:
            rd = csv.DictReader(fh, delimiter='\t')
            for row in rd:
                if 's__Enterococcus_B faecium' not in row.get('classification', ''):
                    continue
                bin_id = row['user_genome']
                src = bins_dir / f'{bin_id}.fna'
                dst = outdir / f'{assembler}_bin{bin_id}_efaecium.fasta'
                if src.exists() and src.stat().st_size > 0:
                    dst.write_bytes(src.read_bytes())

# Build clade-not-in-bin FASTAs per sample+assembler
for sample in samples:
    outdir = root / 'efaecium' / sample
    for assembler in assemblers:
        asm_fa = root / 'assembly' / assembler / sample / ('asm.p_ctg.fasta' if assembler == 'hifiasm_meta' else 'assembly_primary.fa')
        report = root / 'qc' / 'taxonomy' / 'kraken2_fix' / assembler / sample / f'{sample}_kraken_report.txt'
        kout_gz = root / 'qc' / 'taxonomy' / 'kraken2_fix' / assembler / sample / f'{sample}_kraken_output.txt.gz'

        out_fa = outdir / f'{assembler}_kraken_efaecium_clade_not_in_bins.fasta'

        # Build binned contig ID set
        binned_ids = set()
        for f in outdir.glob(f'{assembler}_bin*_efaecium.fasta'):
            with f.open() as fh:
                for line in fh:
                    if line.startswith('>'):
                        binned_ids.add(line[1:].strip().split()[0])

        if not report.exists() or not kout_gz.exists():
            out_fa.write_text('')
            continue

        # Taxids for E. faecium clade (includes rows with Enterococcus + faecium in name)
        clade_taxids = set()
        with report.open() as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) < 6:
                    continue
                name = p[5].strip().lower()
                if 'enterococcus' in name and 'faecium' in name:
                    clade_taxids.add(p[4].strip())

        clade_ids = set()
        with gzip.open(kout_gz, 'rt') as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) < 3:
                    continue
                if p[0] == 'C' and p[2] in clade_taxids:
                    clade_ids.add(p[1])

        target_ids = clade_ids - binned_ids
        wanted = set(target_ids)

        with asm_fa.open() as fi, out_fa.open('w') as fo:
            write = False
            for line in fi:
                if line.startswith('>'):
                    sid = line[1:].strip().split()[0]
                    write = sid in wanted
                if write:
                    fo.write(line)

print('E. faecium extraction complete')
PY
