#!/bin/bash
#
# myloasm_assembly.sh
# Strain-aware metagenomic assembly of PacBio HiFi reads using myloasm.
#
# Depends on: bam_to_fastq.sh (must complete successfully first).
# Submit via the submit_assemblies.sh wrapper, which enforces the SLURM
# afterok dependency on the conversion job.
#
# Input:  gzipped FASTQs produced by bam_to_fastq.sh
#           analyses/enterococcus_diversity_III/reads/{sample}.fastq.gz
# Output: per-sample assemblies in
#           analyses/enterococcus_diversity_III/assembly/myloasm/{sample}/
#
# Sample list: misc_files/enterococcus_diversity_III/pacbio_samples.txt
#   Col 1 = barcode  (matches BAM filename)
#   Col 2 = sample_name (used for output naming; allo_SampleID if unique, else barcode)
#
# Array: one task per sample (6 total).

#SBATCH --array=1-6              # One task per sample
#SBATCH --mem=128G               # Generous allocation for complex stool metagenomes
#SBATCH -c 32                    # Threads passed to myloasm -t
#SBATCH --time=72:00:00          # Allow ample time for complex stool metagenomes
#SBATCH --error=log/enterococcus_diversity_III/myloasm_assembly_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/myloasm_assembly_%A_%a.out
#SBATCH --partition=cpu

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

# Sample list (barcode <TAB> sample_name, no header)
SAMPLE_LIST="misc_files/enterococcus_diversity_III/pacbio_samples.txt"

# Resolve sample name for this array task (barcode not needed here)
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${SAMPLE_LIST})
SAMPLE=$(echo "$LINE" | cut -f2)

# Input FASTQ produced by bam_to_fastq.sh (shared by both assembly scripts)
FASTQ_DIR="analyses/enterococcus_diversity_III/reads"
FASTQ="${FASTQ_DIR}/${SAMPLE}.fastq.gz"

# Assembly output directory
ASSEMBLY_DIR="analyses/enterococcus_diversity_III/assembly/myloasm"
ASM_OUT_DIR="${ASSEMBLY_DIR}/${SAMPLE}"

# Number of threads (must match -c above)
THREADS=32

# ---------------------------------------------------------------------------
# Pre-flight check: verify the input FASTQ exists and is non-empty.
# This guard catches cases where bam_to_fastq.sh produced a corrupt or empty
# file. The SLURM afterok dependency ensures exit 0, but not file integrity.
# ---------------------------------------------------------------------------
if [ ! -s "${FASTQ}" ]; then
    echo "[ERROR] Input FASTQ not found or empty: ${FASTQ}" >&2
    echo "[ERROR] Ensure bam_to_fastq.sh completed successfully for sample: ${SAMPLE}" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Step 1: Assemble with myloasm (--hifi mode)
#
# myloasm is a strain-aware long-read assembler designed for complex
# metagenomic samples. The --hifi flag activates PacBio HiFi-specific
# parameters (assumes <1% error rate, less chimericism).
# myloasm creates the output directory automatically.
# ---------------------------------------------------------------------------
echo "[Step 1] Running myloasm for sample: ${SAMPLE}"

activate_env myloasm

if ! command -v myloasm >/dev/null 2>&1; then
    echo "[ERROR] myloasm not found in active conda env" >&2
    exit 1
fi

myloasm \
    --hifi \
    -t ${THREADS} \
    -o ${ASM_OUT_DIR} \
    ${FASTQ}

conda deactivate

echo "[Done] myloasm assembly complete for sample: ${SAMPLE}"
