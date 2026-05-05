#!/bin/bash
#SBATCH --job-name=prokka_pbp5_extra
#SBATCH --output=logs/prokka_pbp5_extra_%A_%a.out
#SBATCH --error=logs/prokka_pbp5_extra_%A_%a.err
#SBATCH --array=1-8
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2:00:00

# Annotate non-circular pbp5-containing contigs from blast_pbp5_contigs.sh
# (full-assembly search) with Prokka to enable pbp5 neighborhood comparison
# against the circular chromosome annotations from Phase III.
#
# Each task processes one sample × assembler combination. If the contig FASTA
# is empty (no qualifying BLAST hits), the task exits cleanly.
#
# Input:  analyses/enterococcus_diversity_III/non_circular_pbp5/contigs/{tag}_pbp5_contigs.fasta
# Output: analyses/enterococcus_diversity_III/non_circular_pbp5/prokka/{tag}/
#           {tag}.gbk  etc.
#
# Submit after blast_pbp5_contigs.sh completes:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/prokka_pbp5_extra_contigs.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
source activate prokka

# ── Paths ─────────────────────────────────────────────────────────────────────
PROJECT=/data1/xavierj/carlos/bsi_prediction
NCP_ROOT=${PROJECT}/analyses/enterococcus_diversity_III/non_circular_pbp5
CONTIGS_DIR=${NCP_ROOT}/contigs
PROKKA_OUT=${NCP_ROOT}/prokka
REF_GBK=${PROJECT}/misc_files/enterococcus_diversity/efaecium_DO.gbk

mkdir -p "${PROJECT}/logs" "${PROKKA_OUT}"

# ── Array manifest ────────────────────────────────────────────────────────────
SAMPLES=(    ""       "1044E" "1044E"  "1044N" "1044N"  "1179C" "1179C"  "1179I" "1179I" )
ASSEMBLERS=( ""       "hifiasm_meta" "myloasm" "hifiasm_meta" "myloasm" "hifiasm_meta" "myloasm" "hifiasm_meta" "myloasm" )

SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
ASSEMBLER="${ASSEMBLERS[$SLURM_ARRAY_TASK_ID]}"
TAG="${SAMPLE}_${ASSEMBLER}"

echo "[$(date)] Task ${SLURM_ARRAY_TASK_ID}: ${TAG}"

INPUT_FASTA="${CONTIGS_DIR}/${TAG}_pbp5_contigs.fasta"

if [[ ! -s "${INPUT_FASTA}" ]]; then
    echo "[$(date)] No contigs FASTA for ${TAG} (expected ${INPUT_FASTA}) — skipping"
    exit 0
fi

N_CONTIGS=$(grep -c '^>' "${INPUT_FASTA}")
echo "[$(date)] ${N_CONTIGS} contig(s) in ${INPUT_FASTA}"

# ── Sanitize FASTA headers for Prokka (≤20 chars, alphanumeric + _) ──────────
SANITIZED_FASTA="${CONTIGS_DIR}/${TAG}_pbp5_contigs_sanitized.fasta"
python3 - <<PYEOF
from pathlib import Path
import re

src  = Path('${INPUT_FASTA}')
dest = Path('${SANITIZED_FASTA}')

with open(src) as fin, open(dest, 'w') as fout:
    for line in fin:
        if line.startswith('>'):
            # Take first word, truncate at _len- for myloasm
            seqid = line[1:].split()[0]
            seqid = re.sub(r'_len-.*', '', seqid)          # myloasm long headers
            seqid = re.sub(r'[^A-Za-z0-9_]', '_', seqid)  # dots → _
            seqid = seqid[:20]                              # Prokka limit
            fout.write(f'>{seqid}\n')
        else:
            fout.write(line)
PYEOF

# ── Run Prokka ────────────────────────────────────────────────────────────────
OUTDIR="${PROKKA_OUT}/${TAG}"
rm -rf "${OUTDIR}"

prokka \
    --outdir   "${OUTDIR}" \
    --prefix   "${TAG}" \
    --genus    Enterococcus \
    --species  faecium \
    --usegenus \
    --compliant \
    --addgenes \
    --proteins "${REF_GBK}" \
    --cpus     "${SLURM_CPUS_PER_TASK}" \
    "${SANITIZED_FASTA}"

echo "[$(date)] Prokka done → ${OUTDIR}/${TAG}.gbk"
