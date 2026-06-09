#!/bin/bash
#
# genomad_isolates.sh
# Phase IX-F: Prophage detection and secondary plasmid characterisation for
# all 9 complete isolate assemblies using geNomad (Camargo et al. 2023,
# Nature Biotechnology).
#
# A single geNomad end-to-end run produces:
#   {label}_virus_summary.tsv     — proviruses with coordinates + ICTV taxonomy
#   {label}_plasmid_summary.tsv   — plasmid contigs + conjugation gene types +
#                                    flagged AMR genes (cross-validates IX-A/IX-D)
#
# DB setup (one-time on HPC, ~2-3 GB):
#   conda create -n genomad -c bioconda -c conda-forge genomad -y
#   genomad download-database /data1/xavierj/carlos/dbs/genomad_db
#
# Input:  Prokka FNA (full assembly = chromosome + all plasmid contigs)
# Output: analyses/enterococcus_diversity_III/genomad/{label}/
#
# Run on HPC:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/genomad_isolates.sh

#SBATCH --job-name=genomad_isolates
#SBATCH --array=1-9
#SBATCH --output=log/enterococcus_diversity_III/genomad_isolates_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/genomad_isolates_%A_%a.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate genomad

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates"
OUTBASE="${PROJ}/analyses/enterococcus_diversity_III/genomad"
DB_DIR="/data1/xavierj/carlos/dbs/genomad_db/genomad_db"
mkdir -p "${OUTBASE}"

[[ -d "${DB_DIR}" ]] || { echo "[ERROR] geNomad DB not found: ${DB_DIR}" >&2
    echo "       Run: genomad download-database ${DB_DIR}" >&2; exit 1; }

# 9 complete isolates; array index 1-9
LABELS=( cp18 cp19 cp20 cp21 cp23 cp30 cp31 cp32 cp33 )
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"

FNA="${PROKKA}/${LABEL}/${LABEL}.fna"
[[ -s "${FNA}" ]] || { echo "[ERROR] FNA not found: ${FNA}" >&2; exit 1; }

OUTDIR="${OUTBASE}/${LABEL}"
mkdir -p "${OUTDIR}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}"
echo "[INFO] Input: ${FNA}"
echo "[INFO] Output: ${OUTDIR}"

genomad end-to-end \
    --cleanup \
    --splits    8 \
    --threads   "${SLURM_CPUS_PER_TASK:-8}" \
    "${FNA}" \
    "${OUTDIR}" \
    "${DB_DIR}"

echo "[OK] geNomad done for ${LABEL}"

# Quick summary
VIRUS_TSV="${OUTDIR}/${LABEL}_find_proviruses/${LABEL}_provirus_summary.tsv"
PLASMID_TSV="${OUTDIR}/${LABEL}_plasmid_summary/${LABEL}_plasmid_summary.tsv"

if [[ -s "${VIRUS_TSV}" ]]; then
    NPHAGE=$(tail -n +2 "${VIRUS_TSV}" | wc -l)
    echo "[INFO]   Proviruses detected: ${NPHAGE}"
else
    echo "[INFO]   No provirus summary found (may be no proviruses)"
fi

if [[ -s "${PLASMID_TSV}" ]]; then
    NPLASMID=$(tail -n +2 "${PLASMID_TSV}" | wc -l)
    echo "[INFO]   Plasmid contigs: ${NPLASMID}"
fi
