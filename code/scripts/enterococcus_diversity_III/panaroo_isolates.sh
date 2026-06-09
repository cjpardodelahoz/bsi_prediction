#!/bin/bash
#
# panaroo_isolates.sh
# Phase IX-C: Pan-genome analysis of ST18 and ST736 isolates with Panaroo.
#
# Panaroo operates at the gene level, making it robust to Nanopore homopolymer
# errors that would inflate false-positive SNPs. It requires Prokka GFF3 files
# that include an embedded ##FASTA section (standard Prokka output).
#
# Two runs are performed sequentially in the same SLURM job:
#   1. ST18:  cp18, cp19, cp20, cp21, cp23  (5 isolates)
#   2. ST736: cp30, cp31, cp32, cp33         (4 isolates)
#
# Install (one-time on HPC):
#   conda create -n panaroo -c bioconda -c conda-forge panaroo -y
#
# Input:
#   analyses/enterococcus_diversity_III/prokka_isolates/cp{N}/cp{N}.gff
#
# Output:
#   analyses/enterococcus_diversity_III/panaroo_ST18/
#   analyses/enterococcus_diversity_III/panaroo_ST736/
#     gene_presence_absence.csv    core/accessory gene matrix
#     summary_statistics.txt       core/accessory/unique counts
#     pan_genome_reference.fa      pan-genome sequences
#
# Run on HPC:
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/panaroo_isolates.sh

#SBATCH --job-name=panaroo_isolates
#SBATCH --output=log/enterococcus_diversity_III/panaroo_isolates_%j.out
#SBATCH --error=log/enterococcus_diversity_III/panaroo_isolates_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate panaroo

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates"
ANA="${PROJ}/analyses/enterococcus_diversity_III"

THREADS="${SLURM_CPUS_PER_TASK:-16}"

# ── ST18: cp18 cp19 cp20 cp21 cp23 ───────────────────────────────────────────
echo "[INFO] Running Panaroo on ST18 isolates (cp18 cp19 cp20 cp21 cp23)..."
mkdir -p "${ANA}/panaroo_ST18"

ST18_GFFS=(
    "${PROKKA}/cp18/cp18.gff"
    "${PROKKA}/cp19/cp19.gff"
    "${PROKKA}/cp20/cp20.gff"
    "${PROKKA}/cp21/cp21.gff"
    "${PROKKA}/cp23/cp23.gff"
)

for GFF in "${ST18_GFFS[@]}"; do
    [[ -s "${GFF}" ]] || { echo "[ERROR] Missing GFF: ${GFF}" >&2; exit 1; }
done

panaroo \
    -i "${ST18_GFFS[@]}" \
    -o "${ANA}/panaroo_ST18" \
    --clean-mode strict \
    -t "${THREADS}" \
    --remove-invalid-genes

echo "[OK] ST18 Panaroo done"
cat "${ANA}/panaroo_ST18/summary_statistics.txt"

# ── ST736: cp30 cp31 cp32 cp33 ───────────────────────────────────────────────
echo "[INFO] Running Panaroo on ST736 isolates (cp30 cp31 cp32 cp33)..."
mkdir -p "${ANA}/panaroo_ST736"

ST736_GFFS=(
    "${PROKKA}/cp30/cp30.gff"
    "${PROKKA}/cp31/cp31.gff"
    "${PROKKA}/cp32/cp32.gff"
    "${PROKKA}/cp33/cp33.gff"
)

for GFF in "${ST736_GFFS[@]}"; do
    [[ -s "${GFF}" ]] || { echo "[ERROR] Missing GFF: ${GFF}" >&2; exit 1; }
done

panaroo \
    -i "${ST736_GFFS[@]}" \
    -o "${ANA}/panaroo_ST736" \
    --clean-mode strict \
    -t "${THREADS}" \
    --remove-invalid-genes

echo "[OK] ST736 Panaroo done"
cat "${ANA}/panaroo_ST736/summary_statistics.txt"

echo "[DONE] Panaroo outputs:"
echo "  ${ANA}/panaroo_ST18/"
echo "  ${ANA}/panaroo_ST736/"
