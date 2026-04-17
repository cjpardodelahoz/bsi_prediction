#!/bin/bash
#
# hifiasm_meta_assembly.sh
# Metagenomic assembly of PacBio HiFi reads using hifiasm_meta.
#
# Depends on: bam_to_fastq.sh (must complete successfully first).
# Submit via the submit_assemblies.sh wrapper, which enforces the SLURM
# afterok dependency on the conversion job.
#
# Input:  gzipped FASTQs produced by bam_to_fastq.sh
#           analyses/enterococcus_diversity_III/reads/{sample}.fastq.gz
# Output: per-sample assemblies in
#           analyses/enterococcus_diversity_III/assembly/hifiasm_meta/{sample}/
#
# Sample list: misc_files/enterococcus_diversity_III/pacbio_samples.txt
#   Col 1 = barcode  (matches BAM filename)
#   Col 2 = sample_name (used for output naming; allo_SampleID if unique, else barcode)
#
# Array: one task per sample (6 total).

#SBATCH --array=1-6              # One task per sample
#SBATCH --mem=256G               # Increased from 128G; complex stool metagenomes OOM-killed at 128G
#SBATCH -c 32                    # Threads passed to hifiasm_meta -t
#SBATCH --time=72:00:00          # HiFi metagenomic assemblies can be slow
#SBATCH --error=log/enterococcus_diversity_III/hifiasm_meta_assembly_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/hifiasm_meta_assembly_%A_%a.out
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

# Assembly output directory and prefix
ASSEMBLY_DIR="analyses/enterococcus_diversity_III/assembly/hifiasm_meta"
ASM_OUT_DIR="${ASSEMBLY_DIR}/${SAMPLE}"
ASM_PREFIX="${ASM_OUT_DIR}/asm"

# Number of threads (must match -c above)
THREADS=32

# ---------------------------------------------------------------------------
# Pre-flight check: verify the input FASTQ exists and is non-empty.
# This guard catches cases where bam_to_fastq.sh produced a corrupt or empty
# file (e.g., the job was cancelled mid-write). The SLURM afterok dependency
# ensures the conversion job completed with exit 0, but does not verify the
# integrity of the output file.
# ---------------------------------------------------------------------------
if [ ! -s "${FASTQ}" ]; then
    echo "[ERROR] Input FASTQ not found or empty: ${FASTQ}" >&2
    echo "[ERROR] Ensure bam_to_fastq.sh completed successfully for sample: ${SAMPLE}" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Step 1: Assemble with hifiasm_meta
#
# hifiasm_meta is a dedicated metagenomic HiFi assembler (lbcb-sci).
# Default parameters are appropriate for HiFi reads; we pass:
#   -t  number of threads
#   -o  output prefix (produces *.p_ctg.gfa for primary contigs)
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
# Step 2: Convert primary contig GFA to FASTA
#
# hifiasm_meta outputs assembly graphs in GFA format. We extract the primary
# contig sequences (S-lines) and convert them to FASTA for downstream use.
# ---------------------------------------------------------------------------
echo "[Step 2] Converting primary contigs GFA to FASTA: ${SAMPLE}"
awk '/^S/{print ">"$2; print $3}' ${ASM_PREFIX}.p_ctg.gfa \
    > ${ASM_PREFIX}.p_ctg.fasta

echo "[Done] hifiasm_meta assembly complete for sample: ${SAMPLE}"
