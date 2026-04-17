#!/bin/bash
#
# bam_to_fastq.sh
# Converts PacBio HiFi unaligned BAM files to gzipped FASTQ format.
#
# This script must complete successfully (all tasks exit 0) before the
# assembly scripts are submitted. Both hifiasm_meta_assembly.sh and
# myloasm_assembly.sh declare --dependency=afterok:<this_job_id> so that
# they only start once every BAM conversion task has succeeded.
#
# Input:  BAMs at data/reads/pacbio_trial/r84094_20251010_204426/1_B01/hifi_reads/
# Output: gzipped FASTQs at analyses/enterococcus_diversity_III/reads/{sample}.fastq.gz
#
# Sample list: misc_files/enterococcus_diversity_III/pacbio_samples.txt
#   Col 1 = barcode  (matches BAM filename)
#   Col 2 = sample_name (used for output naming)
#
# Array: one task per sample (6 total).

#SBATCH --array=1-6              # One task per sample
#SBATCH --mem=8G                 # BAM-to-FASTQ conversion is not memory intensive
#SBATCH -c 8                     # Threads passed to samtools bam2fq -@
#SBATCH --time=4:00:00           # Generous ceiling; conversion is typically fast
#SBATCH --error=log/enterococcus_diversity_III/bam_to_fastq_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/bam_to_fastq_%A_%a.out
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

activate_env pbtk   # provides bam2fastq (PacBio native converter)

# ---------------------------------------------------------------------------
# Variable definitions
# ---------------------------------------------------------------------------

# Sample list (barcode <TAB> sample_name, no header)
SAMPLE_LIST="misc_files/enterococcus_diversity_III/pacbio_samples.txt"

# Resolve barcode and sample name for this array task
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${SAMPLE_LIST})
BARCODE=$(echo "$LINE" | cut -f1)
SAMPLE=$(echo "$LINE" | cut -f2)

# Input HiFi BAM directory and file pattern (unaligned BAM from PacBio demux)
READS_DIR="data/reads/pacbio_trial/r84094_20251010_204426/1_B01/hifi_reads"
BAM="${READS_DIR}/m84094_251010_225445_s2.hifi_reads.${BARCODE}.bam"

# Output FASTQ (shared by both assembly scripts)
FASTQ_DIR="analyses/enterococcus_diversity_III/reads"
FASTQ="${FASTQ_DIR}/${SAMPLE}.fastq.gz"

# Number of threads for bam2fastq (must match -c above)
THREADS=8

# ---------------------------------------------------------------------------
# Step 1: Convert PacBio HiFi BAM to FASTQ
#
# PacBio delivers reads in unaligned BAM (uBAM) format. We use PacBio's
# native bam2fastq tool (from pbtk) rather than samtools bam2fq. The native
# converter correctly handles CCS/HiFi quality score encoding, avoiding
# read-length assertion errors in downstream HiFi-aware assemblers.
# bam2fastq -o <prefix> writes <prefix>.fastq.gz automatically.
# The job exits non-zero on failure, blocking assembly jobs via afterok.
# ---------------------------------------------------------------------------
echo "[Step 1] Converting BAM to FASTQ: ${BARCODE} -> ${SAMPLE}"
mkdir -p ${FASTQ_DIR}

bam2fastq -j ${THREADS} -o ${FASTQ_DIR}/${SAMPLE} ${BAM}

echo "[Done] BAM to FASTQ conversion complete: ${FASTQ}"
