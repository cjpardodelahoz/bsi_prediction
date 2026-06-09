#!/bin/bash
#
# blastn_plasmids.sh
# Phase IX-A: Extract non-chromosomal contigs from all 9 complete Prokka FNA
# files and run all-vs-all BLASTn for plasmid clustering.
#
# For each isolate the largest contig is the chromosome (excluded).
# Remaining contigs (plasmid candidates) are pooled with BLAST-safe IDs
# derived by stripping the gnl|Prokka| prefix (e.g. EFMCP18_2, EFMCP19_3).
#
# Input:
#   analyses/enterococcus_diversity_III/prokka_isolates/cp{N}/cp{N}.fna
#
# Output:
#   analyses/enterococcus_diversity_III/plasmid_clustering/
#     all_plasmid_contigs.fna        pooled FASTA; IDs: EFMCP18_2 etc.
#     contig_metadata.tsv            contig_id | isolate | size_bp
#     chromosome_sizes.tsv           isolate | chr_contig | chr_size_bp
#     plasmid_db.*                   BLAST nucleotide database
#     blastn_all_vs_all.tsv          outfmt-6 + qlen + slen columns
#
# Run on HPC:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/blastn_plasmids.sh

#SBATCH --job-name=blastn_plasmids
#SBATCH --output=log/enterococcus_diversity_III/blastn_plasmids_%j.out
#SBATCH --error=log/enterococcus_diversity_III/blastn_plasmids_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate blast

PROJ=/data1/xavierj/carlos/bsi_prediction
OUTDIR="${PROJ}/analyses/enterococcus_diversity_III/plasmid_clustering"
mkdir -p "${OUTDIR}"

echo "[INFO] Extracting non-chromosomal contigs from 9 complete isolates..."

python3 - <<'PYEOF'
import sys
from pathlib import Path

proj       = Path('/data1/xavierj/carlos/bsi_prediction')
prokka_base = proj / 'analyses/enterococcus_diversity_III/prokka_isolates'
outdir     = proj / 'analyses/enterococcus_diversity_III/plasmid_clustering'

labels = ['cp18', 'cp19', 'cp20', 'cp21', 'cp23',
          'cp30', 'cp31', 'cp32', 'cp33']

plasmid_rows = []   # contig_id \t isolate \t size_bp
chr_rows     = []   # isolate \t chr_contig \t chr_size_bp
pool_seqs    = []   # (blast_id, sequence_str)

for label in labels:
    fna = prokka_base / label / f'{label}.fna'
    if not fna.exists():
        print(f'[ERROR] {fna} not found', file=sys.stderr)
        sys.exit(1)

    # Parse all contigs
    contigs = {}
    cur_hdr, cur_seq = None, []
    with open(fna) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith('>'):
                if cur_hdr is not None:
                    contigs[cur_hdr] = ''.join(cur_seq)
                cur_hdr = line[1:].strip()
                cur_seq = []
            else:
                cur_seq.append(line)
    if cur_hdr is not None:
        contigs[cur_hdr] = ''.join(cur_seq)

    # Sort by length descending; chromosome = largest
    sorted_c = sorted(contigs.items(), key=lambda x: len(x[1]), reverse=True)
    chr_hdr, chr_seq = sorted_c[0]
    chr_clean = chr_hdr.split('|')[-1] if '|' in chr_hdr else chr_hdr
    chr_rows.append(f'{label}\t{chr_clean}\t{len(chr_seq)}')

    for orig_hdr, seq in sorted_c[1:]:
        blast_id = orig_hdr.split('|')[-1] if '|' in orig_hdr else orig_hdr
        plasmid_rows.append(f'{blast_id}\t{label}\t{len(seq)}')
        pool_seqs.append((blast_id, seq))

    print(f'[INFO] {label}: chr={chr_clean} ({len(chr_seq):,} bp), '
          f'plasmid contigs={len(sorted_c) - 1}', file=sys.stderr)

# Write pooled FASTA (60-bp wrapped)
pooled = outdir / 'all_plasmid_contigs.fna'
with open(pooled, 'w') as fh:
    for bid, seq in pool_seqs:
        fh.write(f'>{bid}\n')
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i+60] + '\n')

# Write contig metadata
meta = outdir / 'contig_metadata.tsv'
with open(meta, 'w') as fh:
    fh.write('contig_id\tisolate\tsize_bp\n')
    for row in plasmid_rows:
        fh.write(row + '\n')

# Write chromosome sizes
chr_tsv = outdir / 'chromosome_sizes.tsv'
with open(chr_tsv, 'w') as fh:
    fh.write('isolate\tchr_contig\tchr_size_bp\n')
    for row in chr_rows:
        fh.write(row + '\n')

print(f'[OK] Pooled {len(pool_seqs)} plasmid contigs → {pooled}', file=sys.stderr)
PYEOF

POOLED="${OUTDIR}/all_plasmid_contigs.fna"
echo "[INFO] Plasmid contig count: $(grep -c '^>' "${POOLED}")"

# Build BLAST nucleotide database
echo "[INFO] Building BLAST database..."
makeblastdb \
    -in  "${POOLED}" \
    -dbtype nucl \
    -out "${OUTDIR}/plasmid_db" \
    -title "plasmid_contigs_phase_IX" \
    -parse_seqids

# All-vs-all BLASTn; qlen and slen appended for bidirectional coverage calc
echo "[INFO] Running all-vs-all BLASTn (${SLURM_CPUS_PER_TASK:-8} threads)..."
blastn \
    -query   "${POOLED}" \
    -db      "${OUTDIR}/plasmid_db" \
    -out     "${OUTDIR}/blastn_all_vs_all.tsv" \
    -outfmt  "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" \
    -perc_identity 85 \
    -word_size 11 \
    -num_threads "${SLURM_CPUS_PER_TASK:-8}" \
    -evalue  1e-10

echo "[OK] BLASTn complete: $(wc -l < "${OUTDIR}/blastn_all_vs_all.tsv") hits"
echo "[DONE] Output directory: ${OUTDIR}"
