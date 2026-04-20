#!/bin/bash
#
# seqkit_stats.sh
# Compute assembly statistics for all hifiasm_meta and myloasm assemblies.
#
# Runs seqkit stats on 8 FASTAs:
#   analyses/enterococcus_diversity_III/assembly/hifiasm_meta/{sample}/asm.p_ctg.fasta
#   analyses/enterococcus_diversity_III/assembly/myloasm/{sample}/assembly_primary.fa
# for samples: bc2017, 1179C, 1179I, 1044E, 1044N, bc2057
#
# Output: analyses/enterococcus_diversity_III/qc/seqkit/assembly_stats.tsv

#SBATCH --job-name=seqkit_stats
#SBATCH --output=log/enterococcus_diversity_III/seqkit_stats_%j.out
#SBATCH --error=log/enterococcus_diversity_III/seqkit_stats_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate hmmerseqkit

SAMPLES=( bc2017 1179C 1179I 1044E 1044N bc2057 )
HFM_DIR="analyses/enterococcus_diversity_III/assembly/hifiasm_meta"
MYL_DIR="analyses/enterococcus_diversity_III/assembly/myloasm"
OUT_DIR="analyses/enterococcus_diversity_III/qc/seqkit"

mkdir -p "${OUT_DIR}"

# Collect all assembly FASTAs into a list
FASTA_LIST=()
for SAMPLE in "${SAMPLES[@]}"; do
    HFM_FASTA="${HFM_DIR}/${SAMPLE}/asm.p_ctg.fasta"
    MYL_FASTA="${MYL_DIR}/${SAMPLE}/assembly_primary.fa"
    [[ -s "${HFM_FASTA}" ]] && FASTA_LIST+=("${HFM_FASTA}") || echo "WARNING: missing or empty ${HFM_FASTA}"
    [[ -s "${MYL_FASTA}" ]] && FASTA_LIST+=("${MYL_FASTA}") || echo "WARNING: missing or empty ${MYL_FASTA}"
done

echo "Running seqkit stats on ${#FASTA_LIST[@]} assemblies..."
seqkit stats -a -T "${FASTA_LIST[@]}" > "${OUT_DIR}/assembly_stats.tsv"

echo "Done. Output: ${OUT_DIR}/assembly_stats.tsv"
