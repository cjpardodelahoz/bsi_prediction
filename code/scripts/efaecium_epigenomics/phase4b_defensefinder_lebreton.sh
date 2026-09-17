#!/bin/bash
#SBATCH --array=1-73
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=01:00:00
#SBATCH --error=log/efaecium_epigenomics/phase4b_defensefinder_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase4b_defensefinder_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/defensefinder

DEFENSEFINDER=/data1/xavierj/carlos/envs/defensefinder/bin/defense-finder
SAMPLES=misc_files/efaecium_epigenomics/lebreton_accessions.txt
PROKKA_BASE=analyses/efaecium_epigenomics/phase4b/prokka
OUT_BASE=analyses/efaecium_epigenomics/phase4b/defensefinder

ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${SAMPLES})
FAA=${PROKKA_BASE}/${ACC}/${ACC}.faa
OUTD=${OUT_BASE}/${ACC}

# Skip if already done
if [ -f "${OUTD}/${ACC}_defense_finder_systems.tsv" ]; then
    echo "[skip] ${ACC} already done"
    exit 0
fi

# Wait for Prokka output (dependency via sbatch --dependency not used here,
# but Prokka array finishes in <10 min so this job will always have input)
if [ ! -f "${FAA}" ]; then
    echo "[error] FAA not found: ${FAA}"
    exit 1
fi

mkdir -p ${OUTD}

${DEFENSEFINDER} run \
    --workers 4 \
    --models-dir /data1/xavierj/carlos/dbs/defensefinder \
    --out-dir ${OUTD} \
    ${FAA}
