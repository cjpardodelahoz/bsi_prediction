#!/bin/bash
#
# amrfinderplus_isolates.sh
# Phase IX-B (part 2): Screen all 9 complete isolate assemblies with
# NCBI AMRFinderPlus (--organism Enterococcus_faecium).
#
# AMRFinderPlus complements abricate: uses NCBI curated AMR HMMs, detects
# point mutations in known resistance genes, and provides standardised AMR
# gene nomenclature (AMRFinder gene symbol + subclass).
#
# Input:  Prokka FNA + GFF (full assembly; all contigs)
# Output: analyses/enterococcus_diversity_III/amrfinderplus/{label}_amrfinder.tsv
#
# Install (one-time on HPC):
#   conda create -n amrfinderplus -c bioconda -c conda-forge ncbi-amrfinderplus -y
#   conda activate amrfinderplus && amrfinder --update
#
# Run on HPC:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/amrfinderplus_isolates.sh

#SBATCH --job-name=amrfinderplus_isolates
#SBATCH --output=log/enterococcus_diversity_III/amrfinderplus_isolates_%j.out
#SBATCH --error=log/enterococcus_diversity_III/amrfinderplus_isolates_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate amrfinderplus

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates"
OUTDIR="${PROJ}/analyses/enterococcus_diversity_III/amrfinderplus"
mkdir -p "${OUTDIR}"

LABELS=( cp18 cp19 cp20 cp21 cp23 cp30 cp31 cp32 cp33 )

for LABEL in "${LABELS[@]}"; do
    FNA="${PROKKA}/${LABEL}/${LABEL}.fna"
    GFF="${PROKKA}/${LABEL}/${LABEL}.gff"
    [[ -s "${FNA}" ]] || { echo "[ERROR] FNA not found: ${FNA}" >&2; exit 1; }
    [[ -s "${GFF}" ]] || { echo "[ERROR] GFF not found: ${GFF}" >&2; exit 1; }

    OUT="${OUTDIR}/${LABEL}_amrfinder.tsv"
    echo "[INFO] Processing ${LABEL}..."

    # Run with nucleotide + GFF for locus-tag-aware output.
    # --organism sets species-specific point-mutation thresholds.
    amrfinder \
        --nucleotide "${FNA}" \
        --gff        "${GFF}" \
        --organism   Enterococcus_faecium \
        --output     "${OUT}" \
        --threads    "${SLURM_CPUS_PER_TASK:-4}" \
        --name       "${LABEL}"

    HITS=$(tail -n +2 "${OUT}" | wc -l)
    echo "[INFO]   ${LABEL}: ${HITS} AMR hits"
done

# Merge into single table
MERGED="${OUTDIR}/all_amrfinder.tsv"
head -1 "${OUTDIR}/cp18_amrfinder.tsv" > "${MERGED}"
for LABEL in "${LABELS[@]}"; do
    tail -n +2 "${OUTDIR}/${LABEL}_amrfinder.tsv" >> "${MERGED}"
done

echo "[OK] Total AMRFinder hits: $(tail -n +2 "${MERGED}" | wc -l)"
echo "[DONE] Results in: ${OUTDIR}"
