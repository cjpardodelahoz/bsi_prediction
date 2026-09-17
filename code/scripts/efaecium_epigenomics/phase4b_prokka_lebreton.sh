#!/bin/bash
#SBATCH --array=1-73
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=01:00:00
#SBATCH --error=log/efaecium_epigenomics/phase4b_prokka_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase4b_prokka_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate prokka

SAMPLES=misc_files/efaecium_epigenomics/lebreton_accessions.txt
FASTA_DIR=analyses/enterococcus_diversity/genomes/lebreton_2013/fasta
OUT_BASE=analyses/efaecium_epigenomics/phase4b/prokka

ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${SAMPLES})
OUTD=${OUT_BASE}/${ACC}

# Skip if already done
if [ -f "${OUTD}/${ACC}.faa" ]; then
    echo "[skip] ${ACC} already annotated"
    exit 0
fi

mkdir -p ${OUTD}

prokka \
    --outdir ${OUTD} \
    --prefix ${ACC} \
    --genus Enterococcus \
    --species faecium \
    --cpus 4 \
    --force \
    --quiet \
    ${FASTA_DIR}/${ACC}.fna
