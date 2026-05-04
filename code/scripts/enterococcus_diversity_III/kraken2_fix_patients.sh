#!/bin/bash
#SBATCH --job-name=kraken2_fix_pat
#SBATCH --array=1-8
#SBATCH --output=log/enterococcus_diversity_III/kraken2_fix_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/kraken2_fix_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate kraken2

ROOT=/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III
DB=/data1/xavierj/carlos/dbs/kraken/18042025
SAMPLES=(1179C 1179I 1044E 1044N)
ASSEMBLERS=(hifiasm_meta myloasm)

IDX=$((SLURM_ARRAY_TASK_ID - 1))
ASSEMBLER=${ASSEMBLERS[$((IDX / 4))]}
SAMPLE=${SAMPLES[$((IDX % 4))]}

if [[ "$ASSEMBLER" == "hifiasm_meta" ]]; then
  FASTA="$ROOT/assembly/hifiasm_meta/$SAMPLE/asm.p_ctg.fasta"
else
  FASTA="$ROOT/assembly/myloasm/$SAMPLE/assembly_primary.fa"
fi

OUTDIR="$ROOT/qc/taxonomy/kraken2_fix/$ASSEMBLER/$SAMPLE"
mkdir -p "$OUTDIR"

kraken2 --db "$DB" --threads 16 \
  --report "$OUTDIR/${SAMPLE}_kraken_report.txt" \
  --output "$OUTDIR/${SAMPLE}_kraken_output.txt" \
  "$FASTA"

gzip -f "$OUTDIR/${SAMPLE}_kraken_output.txt"
