#!/bin/bash
#SBATCH --array=1-9
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=02:00:00
#SBATCH --error=log/efaecium_epigenomics/phase3_defensefinder_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase3_defensefinder_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/defensefinder
DEFENSEFINDER=/data1/xavierj/carlos/envs/defensefinder/bin/defense-finder
DF_MODELS=/data1/xavierj/carlos/dbs/defensefinder

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase3_chromosomes.tsv
PROKKA_DIR=analyses/efaecium_epigenomics/phase3/prokka
OUT_DIR=analyses/efaecium_epigenomics/phase3/defensefinder
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
GENOME_ID=$(echo "$LINE" | cut -f1)

FAA=${PROKKA_DIR}/${GENOME_ID}/${GENOME_ID}.faa
OUT_SAMPLE_DIR=${OUT_DIR}/${GENOME_ID}
mkdir -p ${OUT_SAMPLE_DIR}

echo "[$(date)] GENOME_ID=${GENOME_ID}"

# --- Step 1: DefenseFinder ---
${DEFENSEFINDER} run \
    --workers ${THREADS} \
    --models-dir ${DF_MODELS} \
    --out-dir ${OUT_SAMPLE_DIR} \
    ${FAA}

echo "[$(date)] DefenseFinder hits: $(wc -l < ${OUT_SAMPLE_DIR}/${GENOME_ID}_defense_finder_systems.tsv 2>/dev/null || echo '?')"
echo "[$(date)] Done: ${GENOME_ID}"
