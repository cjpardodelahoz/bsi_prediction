#!/bin/bash
#
# hifiasm_meta_assembly_512g.sh
# Re-run of the 4 samples (bc2017, 1179C, 1179I, 1044N) that OOM-killed at
# 256 GB in job 18822274.  Uses --array=1,2,3,5 to target only those tasks
# from the original pacbio_samples.txt ordering.
#
# Input:  gzipped FASTQs already produced by bam_to_fastq.sh (job 18822273)
#           analyses/enterococcus_diversity_III/reads/{sample}.fastq.gz
# Output: per-sample assemblies in
#           analyses/enterococcus_diversity_III/assembly/hifiasm_meta/{sample}/

#SBATCH --array=1,2,3,5          # bc2017(1), 1179C(2), 1179I(3), 1044N(5)
#SBATCH --mem=512G               # Bumped from 256G after OOM kills
#SBATCH -c 32
#SBATCH --time=72:00:00
#SBATCH --error=log/enterococcus_diversity_III/hifiasm_meta_512g_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/hifiasm_meta_512g_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

# ---------------------------------------------------------------------------
# Conda activation
# ---------------------------------------------------------------------------
source $(conda info --base)/etc/profile.d/conda.sh

activate_env() {
    local env_name="$1"
    local env_path="$HOME/$1"
    if conda activate "${env_name}" 2>/dev/null; then
        return 0
    fi
    if [ -d "${env_path}" ]; then
        echo "[WARN] Conda env name '${env_name}' not registered. Falling back to path: ${env_path}" >&2
        conda activate "${env_path}"
        return 0
    fi
    echo "[ERROR] Could not activate conda env '${env_name}' by name or at '${env_path}'" >&2
    echo "[ERROR] Create it with: conda env create -f software/conda/${env_name}.yml" >&2
    exit 1
}

# ---------------------------------------------------------------------------
# Variable definitions
# ---------------------------------------------------------------------------
SAMPLE_LIST="misc_files/enterococcus_diversity_III/pacbio_samples.txt"
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${SAMPLE_LIST})
SAMPLE=$(echo "$LINE" | cut -f2)

FASTQ_DIR="analyses/enterococcus_diversity_III/reads"
FASTQ="${FASTQ_DIR}/${SAMPLE}.fastq.gz"

ASSEMBLY_DIR="analyses/enterococcus_diversity_III/assembly/hifiasm_meta"
ASM_OUT_DIR="${ASSEMBLY_DIR}/${SAMPLE}"
ASM_PREFIX="${ASM_OUT_DIR}/asm"

THREADS=32

# ---------------------------------------------------------------------------
# Pre-flight check
# ---------------------------------------------------------------------------
if [ ! -s "${FASTQ}" ]; then
    echo "[ERROR] Input FASTQ not found or empty: ${FASTQ}" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Step 1: Assemble with hifiasm_meta
# ---------------------------------------------------------------------------
echo "[Step 1] Running hifiasm_meta for sample: ${SAMPLE}"
mkdir -p ${ASM_OUT_DIR}
activate_env hifiasm

if ! command -v hifiasm_meta >/dev/null 2>&1; then
    echo "[ERROR] hifiasm_meta not found in active conda env" >&2
    exit 1
fi

hifiasm_meta \
    -t ${THREADS} \
    -o ${ASM_PREFIX} \
    ${FASTQ}

conda deactivate

# ---------------------------------------------------------------------------
# Step 2: GFA -> FASTA
# ---------------------------------------------------------------------------
echo "[Step 2] Converting primary contigs GFA to FASTA: ${SAMPLE}"
if [ ! -s "${ASM_PREFIX}.p_ctg.gfa" ]; then
    echo "[ERROR] Missing GFA output: ${ASM_PREFIX}.p_ctg.gfa" >&2
    exit 1
fi

awk '/^S/{print ">"$2; print $3}' ${ASM_PREFIX}.p_ctg.gfa \
    > ${ASM_PREFIX}.p_ctg.fasta

echo "[Done] hifiasm_meta assembly complete for sample: ${SAMPLE}"
