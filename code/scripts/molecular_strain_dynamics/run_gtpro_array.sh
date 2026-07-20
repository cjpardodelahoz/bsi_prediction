#!/bin/bash
#SBATCH --job-name=gtpro_geno
#SBATCH --output=analyses/molecular_strain_dynamics/logs/gtpro_%A_%a.out
#SBATCH --error=analyses/molecular_strain_dynamics/logs/gtpro_%A_%a.err
#SBATCH --array=1-1266%80
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --partition=cpu

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
GTPRO=/data1/xavierj/carlos/software/gt-pro/GT_Pro
DB=/data1/xavierj/carlos/dbs/gtpro/20190723_881species
SAMPLES="${PROJ}/analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv"
OUTDIR="${PROJ}/analyses/molecular_strain_dynamics/gtpro/raw"

# Ensure correct Python for any GT-Pro Python helpers
export PATH="/data1/xavierj/carlos/conda_envs/python3/bin:${PATH}"

mkdir -p "${OUTDIR}"

# Get sample for this array task (skip header: row 1 = header, row 2 = first sample)
LINE=$(( SLURM_ARRAY_TASK_ID + 1 ))
ROW=$(sed -n "${LINE}p" "${SAMPLES}")
SAMPLE=$(echo "${ROW}" | cut -f2)
FQ1=$(echo "${ROW}"    | cut -f7)
# Translate isabl data path: manifest has /data/brinkvd/ but actual location is /data1/collab004/
FQ1=$(echo "${FQ1}" | sed 's|/data/brinkvd/|/data1/collab004/|')

echo "[$(date)] Processing sample: ${SAMPLE}"
echo "  R1: ${FQ1}"

if [[ -z "${SAMPLE}" ]] || [[ -z "${FQ1}" ]]; then
    echo "ERROR: Empty sample or FQ1 path at line ${LINE}"
    exit 1
fi

if [[ ! -f "${FQ1}" ]]; then
    echo "WARNING: FQ1 not found: ${FQ1} — skipping"
    exit 0
fi

# Run GT-Pro genotype using R1 only
# -l 28 -m 30: use the pre-built small index files (lmer_index_28.bin, mmer_bloom_30.bin)
# Without this, gt_pro auto-selects l=32,m=36 for 32GB RAM, tries to CREATE 16+8GB files → OOM
"${GTPRO}" genotype \
    -d "${DB}" \
    -t "${SLURM_CPUS_PER_TASK}" \
    -l 28 -m 30 \
    -o "${OUTDIR}/${SAMPLE}" \
    "${FQ1}"

echo "[$(date)] Done: ${SAMPLE}"
