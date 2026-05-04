#!/bin/bash
#
# extract_all_circular_contigs.sh
# Extract all circular contigs >= 2 Mb from all patient-sample assemblies.
#
# Reads raw assembly FASTAs (not VAMB bin FASTAs) to avoid bin contamination.
# Circularity detection: hifiasm_meta contig IDs end in 'c'; myloasm headers
# contain 'circular-yes'.
#
# Input:  analyses/enterococcus_diversity_III/assembly/{assembler}/{sample}/
# Output: analyses/enterococcus_diversity_III/all_circular_contigs/
#           {sample}/{assembler}_{contig_id}.fasta  (one per contig)
#           circular_manifest.tsv                   (provenance manifest)
#
# Run:
#   sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
#     /data1/xavierj/carlos/bsi_prediction/code/scripts/enterococcus_diversity_III/extract_all_circular_contigs.sh

#SBATCH --job-name=extract_circulars
#SBATCH --mem=4G
#SBATCH -c 2
#SBATCH --time=00:15:00
#SBATCH --error=log/enterococcus_diversity_III/extract_circulars_%j.err
#SBATCH --output=log/enterococcus_diversity_III/extract_circulars_%j.out
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate python3

PROJDIR=/data1/xavierj/carlos/bsi_prediction

echo "[INFO] Extracting circular contigs >= 2 Mb from all patient assemblies..."
python3 "${PROJDIR}/code/scripts/enterococcus_diversity_III/extract_all_circular_contigs.py"

echo "[INFO] Done."
