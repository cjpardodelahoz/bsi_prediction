#!/bin/bash
#
# mobsuite_isolates.sh
# Phase IX-D: Replicon typing and mobility prediction for all 9 complete
# isolate assemblies using MOB-suite mob_recon.
#
# MOB-suite classifies each plasmid contig by:
#   - Rep type (Inc group / replicon family)
#   - Relaxase type (MOB family)
#   - Predicted mobility: Conjugative / Mobilizable / Non-mobilizable
#   - MOB-cluster ID (reference plasmid cluster)
#
# DB setup (one-time on HPC, ~473 MB download):
#   conda create -n mob_suite -c bioconda -c conda-forge mob_suite -y
#   conda activate mob_suite
#   mkdir -p /data1/xavierj/carlos/dbs/mob_suite_db
#   mob_init --database_directory /data1/xavierj/carlos/dbs/mob_suite_db
#
# Input:  Prokka FNA (full assembly = chromosome + all plasmid contigs)
# Output: analyses/enterococcus_diversity_III/mob_recon/{label}/
#           chromosome.fasta  plasmid_*.fasta  mobtyper_results.txt
#           contig_report.txt  mge.report.txt
#
# Run on HPC:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/mobsuite_isolates.sh

#SBATCH --job-name=mobsuite_isolates
#SBATCH --output=log/enterococcus_diversity_III/mobsuite_isolates_%j.out
#SBATCH --error=log/enterococcus_diversity_III/mobsuite_isolates_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mob_suite

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates"
OUTBASE="${PROJ}/analyses/enterococcus_diversity_III/mob_recon"
DB_DIR="/data1/xavierj/carlos/dbs/mob_suite_db"
mkdir -p "${OUTBASE}"

[[ -d "${DB_DIR}" ]] || { echo "[ERROR] MOB-suite DB not found: ${DB_DIR}" >&2
    echo "       Run: mob_init --database_directory ${DB_DIR}" >&2; exit 1; }

LABELS=( cp18 cp19 cp20 cp21 cp23 cp30 cp31 cp32 cp33 )

for LABEL in "${LABELS[@]}"; do
    FNA="${PROKKA}/${LABEL}/${LABEL}.fna"
    [[ -s "${FNA}" ]] || { echo "[ERROR] FNA not found: ${FNA}" >&2; exit 1; }

    OUT="${OUTBASE}/${LABEL}"
    mkdir -p "${OUT}"
    echo "[INFO] Processing ${LABEL}..."

    mob_recon \
        --infile           "${FNA}" \
        --outdir           "${OUT}" \
        --database_directory "${DB_DIR}" \
        --num_threads      "${SLURM_CPUS_PER_TASK:-4}" \
        --force

    echo "[INFO]   Done: $(ls "${OUT}"/*.fasta 2>/dev/null | wc -l) replicons identified"
done

# Collect mob_typer summary across all isolates
SUMMARY="${OUTBASE}/all_mobtyper_results.tsv"
FIRST=1
for LABEL in "${LABELS[@]}"; do
    F="${OUTBASE}/${LABEL}/mobtyper_results.txt"
    if [[ -s "${F}" ]]; then
        if [[ "${FIRST}" == "1" ]]; then
            head -1 "${F}" > "${SUMMARY}"
            FIRST=0
        fi
        tail -n +2 "${F}" >> "${SUMMARY}"
    fi
done

echo "[OK] MOB-suite complete. Summary: ${SUMMARY}"
echo "[DONE] Results in: ${OUTBASE}"
