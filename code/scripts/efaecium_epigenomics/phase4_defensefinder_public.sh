#!/bin/bash
#SBATCH --array=1-1910%100
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/efaecium_epigenomics/phase4_defensefinder_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase4_defensefinder_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/defensefinder

DEFENSEFINDER=/data1/xavierj/carlos/envs/defensefinder/bin/defense-finder
DF_MODELS=/data1/xavierj/carlos/dbs/defensefinder

# --- Variables ---
ACCESSIONS=analyses/efaecium_public/qc_pass_accessions.txt
PROKKA_DIR=analyses/efaecium_public/prokka
OUT_DIR=analyses/efaecium_epigenomics/phase4/defensefinder
THREADS=$SLURM_CPUS_PER_TASK

ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${ACCESSIONS})
FAA=${PROKKA_DIR}/${ACC}/${ACC}.faa
OUT_SAMPLE_DIR=${OUT_DIR}/${ACC}

# Skip if already done
if [[ -f "${OUT_SAMPLE_DIR}/${ACC}_defense_finder_systems.tsv" ]]; then
    echo "[$(date)] SKIP: ${ACC} already done"
    exit 0
fi

mkdir -p ${OUT_SAMPLE_DIR}

echo "[$(date)] ACC=${ACC}"

# --- Step 1: DefenseFinder ---
${DEFENSEFINDER} run \
    --workers ${THREADS} \
    --models-dir ${DF_MODELS} \
    --out-dir ${OUT_SAMPLE_DIR} \
    ${FAA}

echo "[$(date)] DefenseFinder hits: $(wc -l < ${OUT_SAMPLE_DIR}/${ACC}_defense_finder_systems.tsv 2>/dev/null || echo '?')"
echo "[$(date)] Done: ${ACC}"
