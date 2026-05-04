#!/bin/bash
#
# sort_efaecium_contigs.sh
# Sort E. faecium contigs from all patient assemblies into per-sample output directories.
#
# Two parallel filtering strategies operating at the individual contig level:
#
#   Step A — GTDB-confirmed circular chromosomes (>= 2 Mb):
#     Parses gtdb_circular/gtdbtk.bac120.summary.tsv and copies contigs
#     classified as s__Enterococcus_B faecium from all_circular_contigs/.
#     Output: efaecium/{sample}/{assembler}_circular_{contig_id}.fasta
#
#   Step B — Kraken2 E. faecium clade contigs (linear + small circular):
#     Parses per-contig Kraken2 outputs from kraken2/{assembler}/{sample}/.
#     Collects all contigs assigned to the E. faecium clade, then excludes
#     any contig_id already captured by Step A (via circular_manifest.tsv).
#     Output: efaecium/{sample}/{assembler}_kraken_efaecium_linear.fasta
#
# Together these two sets represent the primary E. faecium contig collection
# for downstream strain typing and analysis.
#
# Input:
#   analyses/enterococcus_diversity_III/all_circular_contigs/  (Step A FASTAs)
#   analyses/enterococcus_diversity_III/all_circular_contigs/circular_manifest.tsv
#   analyses/enterococcus_diversity_III/gtdb_circular/gtdbtk.bac120.summary.tsv
#   analyses/enterococcus_diversity_III/kraken2/{assembler}/{sample}/  (Step B)
#   analyses/enterococcus_diversity_III/assembly/{assembler}/{sample}/  (Step B seqs)
# Output:
#   analyses/enterococcus_diversity_III/efaecium/{sample}/
#     {assembler}_circular_{contig_id}.fasta
#     {assembler}_kraken_efaecium_linear.fasta
#
# Run after gtdbtk_all_circular.sh completes:
#   sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
#     /data1/xavierj/carlos/bsi_prediction/code/scripts/enterococcus_diversity_III/sort_efaecium_contigs.sh

#SBATCH --job-name=sort_efaecium
#SBATCH --mem=8G
#SBATCH -c 2
#SBATCH --time=00:30:00
#SBATCH --error=log/enterococcus_diversity_III/sort_efaecium_%j.err
#SBATCH --output=log/enterococcus_diversity_III/sort_efaecium_%j.out
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate python3

PROJDIR=/data1/xavierj/carlos/bsi_prediction

python3 - <<'PY'
from pathlib import Path
import csv
import gzip
import shutil

ROOT = Path('/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III')
SAMPLES = ['1179C', '1179I', '1044E', '1044N']
ASSEMBLERS = {
    'hifiasm_meta': 'asm.p_ctg.fasta',
    'myloasm': 'assembly_primary.fa',
}

# -----------------------------------------------------------------------
# Load circular contig manifest (all circular >=2Mb from all assemblies)
# -----------------------------------------------------------------------
manifest_path = ROOT / 'all_circular_contigs' / 'circular_manifest.tsv'
if not manifest_path.exists():
    raise FileNotFoundError(f'Manifest not found: {manifest_path}')

manifest_rows = []
with manifest_path.open() as fh:
    rd = csv.DictReader(fh, delimiter='\t')
    for row in rd:
        manifest_rows.append(row)

print(f'[INFO] Manifest loaded: {len(manifest_rows)} circular contigs')

# -----------------------------------------------------------------------
# Step A: Copy GTDB-confirmed E. faecium circular contigs
# -----------------------------------------------------------------------
gtdb_summary = ROOT / 'gtdb_circular' / 'gtdbtk.bac120.summary.tsv'
if not gtdb_summary.exists():
    raise FileNotFoundError(f'GTDB-Tk summary not found: {gtdb_summary}')

faecium_genomes = {}  # genome_id -> classification
with gtdb_summary.open() as fh:
    rd = csv.DictReader(fh, delimiter='\t')
    for row in rd:
        if 's__Enterococcus_B faecium' in row.get('classification', ''):
            faecium_genomes[row['user_genome']] = row['classification']

print(f'[INFO] GTDB E. faecium genomes: {len(faecium_genomes)}')

# Genome ID format in staged dir: {sample}__{assembler}_{contig_id}
for genome_id in faecium_genomes:
    parts = genome_id.split('__', 1)
    if len(parts) != 2:
        print(f'[WARN] Unexpected genome_id format: {genome_id}')
        continue
    sample = parts[0]
    rest = parts[1]  # {assembler}_{contig_id}

    assembler = None
    for asm in ASSEMBLERS:
        if rest.startswith(asm + '_'):
            assembler = asm
            contig_id = rest[len(asm) + 1:]
            break
    if assembler is None:
        print(f'[WARN] Cannot parse assembler from: {rest}')
        continue

    src = ROOT / 'all_circular_contigs' / sample / f'{rest}.fasta'
    if not src.exists():
        print(f'[WARN] Source FASTA not found: {src}')
        continue

    out_dir = ROOT / 'efaecium' / sample
    out_dir.mkdir(parents=True, exist_ok=True)
    dst = out_dir / f'{assembler}_circular_{contig_id}.fasta'
    shutil.copy2(src, dst)
    print(f'  [A] {sample}/{assembler}_circular_{contig_id}.fasta')

# -----------------------------------------------------------------------
# Step B: Kraken2 E. faecium clade contigs (excluding circular >=2Mb)
# -----------------------------------------------------------------------
for sample in SAMPLES:
    # Build set of all circular contig IDs for this sample (any assembler)
    # to exclude from the Kraken2 linear set
    circular_ids_this_sample = {
        row['contig_id']
        for row in manifest_rows
        if row['sample'] == sample
    }

    for assembler, asm_fname in ASSEMBLERS.items():
        kraken_dir = ROOT / 'kraken2' / assembler / sample
        report = kraken_dir / f'{sample}_kraken_report.txt'
        kout_gz = kraken_dir / f'{sample}_kraken_output.txt.gz'
        asm_fa = ROOT / 'assembly' / assembler / sample / asm_fname

        out_dir = ROOT / 'efaecium' / sample
        out_dir.mkdir(parents=True, exist_ok=True)
        out_fa = out_dir / f'{assembler}_kraken_efaecium_linear.fasta'

        if not report.exists() or not kout_gz.exists() or not asm_fa.exists():
            print(f'[WARN] Missing files for {sample}/{assembler} — writing empty FASTA')
            out_fa.write_text('')
            continue

        # Collect E. faecium clade taxids from report
        clade_taxids = set()
        with report.open() as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) < 6:
                    continue
                name = p[5].strip().lower()
                if 'enterococcus' in name and 'faecium' in name:
                    clade_taxids.add(p[4].strip())

        # Collect classified contig IDs
        clade_contig_ids = set()
        with gzip.open(kout_gz, 'rt') as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) >= 3 and p[0] == 'C' and p[2] in clade_taxids:
                    clade_contig_ids.add(p[1])

        # Exclude circular >=2Mb contigs already handled in Step A
        target_ids = clade_contig_ids - circular_ids_this_sample

        # Write FASTA
        written = 0
        with asm_fa.open() as fi, out_fa.open('w') as fo:
            write = False
            for line in fi:
                if line.startswith('>'):
                    sid = line[1:].strip().split()[0]
                    write = sid in target_ids
                    if write:
                        written += 1
                if write:
                    fo.write(line)

        print(f'  [B] {sample}/{assembler}_kraken_efaecium_linear.fasta: {written} contigs')

print('[INFO] Sorting complete.')
PY
