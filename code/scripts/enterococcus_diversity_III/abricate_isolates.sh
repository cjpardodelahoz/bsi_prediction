#!/bin/bash
#
# abricate_isolates.sh
# Phase IX-B (part 1): Screen all 9 complete isolate assemblies with abricate
# using the CARD, VFDB, and PlasmidFinder databases.
#
# Input:  Prokka FNA (full assembly = chromosome + all plasmid contigs)
# Output: analyses/enterococcus_diversity_III/abricate/{label}_{db}.tsv
#
# Install (one-time on HPC):
#   conda create -n abricate -c bioconda -c conda-forge abricate -y
#   conda activate abricate && abricate --setupdb
#
# Run on HPC:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/abricate_isolates.sh

#SBATCH --job-name=abricate_isolates
#SBATCH --output=log/enterococcus_diversity_III/abricate_isolates_%j.out
#SBATCH --error=log/enterococcus_diversity_III/abricate_isolates_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate abricate

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates"
OUTDIR="${PROJ}/analyses/enterococcus_diversity_III/abricate"
mkdir -p "${OUTDIR}"

# 9 complete isolates (cp24/25/26 partials excluded)
LABELS=( cp18 cp19 cp20 cp21 cp23 cp30 cp31 cp32 cp33 )
DBS=( card vfdb plasmidfinder )

for LABEL in "${LABELS[@]}"; do
    FNA="${PROKKA}/${LABEL}/${LABEL}.fna"
    [[ -s "${FNA}" ]] || { echo "[ERROR] FNA not found: ${FNA}" >&2; exit 1; }
    echo "[INFO] Processing ${LABEL}..."

    for DB in "${DBS[@]}"; do
        OUT="${OUTDIR}/${LABEL}_${DB}.tsv"
        abricate \
            --db   "${DB}" \
            --minid  80 \
            --mincov 70 \
            --quiet \
            "${FNA}" > "${OUT}"
        HITS=$(grep -v '^#FILE' "${OUT}" | wc -l)
        echo "[INFO]   ${DB}: ${HITS} hits"
    done
done

# Merge all CARD results into a single summary TSV
echo "[INFO] Merging CARD results..."
CARD_MERGED="${OUTDIR}/all_card.tsv"
head -1 "${OUTDIR}/cp18_card.tsv" > "${CARD_MERGED}"
for LABEL in "${LABELS[@]}"; do
    tail -n +2 "${OUTDIR}/${LABEL}_card.tsv" >> "${CARD_MERGED}"
done

# Merge all plasmidfinder results
PLASMIDFINDER_MERGED="${OUTDIR}/all_plasmidfinder.tsv"
head -1 "${OUTDIR}/cp18_plasmidfinder.tsv" > "${PLASMIDFINDER_MERGED}"
for LABEL in "${LABELS[@]}"; do
    tail -n +2 "${OUTDIR}/${LABEL}_plasmidfinder.tsv" >> "${PLASMIDFINDER_MERGED}"
done

echo "[OK] Total CARD hits across all isolates: $(tail -n +2 "${CARD_MERGED}" | wc -l)"
echo "[DONE] Results in: ${OUTDIR}"
