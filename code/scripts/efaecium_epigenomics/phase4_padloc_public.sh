#!/bin/bash
#SBATCH --array=1-1910%100
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/efaecium_epigenomics/phase4_padloc_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase4_padloc_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/padloc

PADLOC=/data1/xavierj/carlos/envs/padloc/bin/padloc

# --- Variables ---
ACCESSIONS=analyses/efaecium_public/qc_pass_accessions.txt
PROKKA_DIR=analyses/efaecium_public/prokka
OUT_DIR=analyses/efaecium_epigenomics/phase4/padloc
THREADS=$SLURM_CPUS_PER_TASK

ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${ACCESSIONS})
FAA=${PROKKA_DIR}/${ACC}/${ACC}.faa
GFF=${PROKKA_DIR}/${ACC}/${ACC}.gff
OUT_SAMPLE_DIR=${OUT_DIR}/${ACC}

# Skip if already done
if [[ -f "${OUT_SAMPLE_DIR}/${ACC}_padloc.csv" ]]; then
    echo "[$(date)] SKIP: ${ACC} already done"
    exit 0
fi

mkdir -p ${OUT_SAMPLE_DIR}

echo "[$(date)] ACC=${ACC}"

# --- Step 1: PADLOC ---
${PADLOC} \
    --faa ${FAA} \
    --gff ${GFF} \
    --outdir ${OUT_SAMPLE_DIR} \
    --cpu ${THREADS}

echo "[$(date)] PADLOC hits: $(wc -l < ${OUT_SAMPLE_DIR}/${ACC}_padloc.csv 2>/dev/null || echo '?')"
echo "[$(date)] Done: ${ACC}"
