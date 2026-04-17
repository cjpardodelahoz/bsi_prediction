#!/usr/bin/env bash
#
# submit_assemblies.sh
# Submission wrapper for the PacBio HiFi assembly pipeline.
#
# Submits four SLURM array jobs in order:
#   1. bam_to_fastq.sh              — converts BAMs to FASTQs (6 tasks)
#   2. hifiasm_meta_assembly.sh     — 256G cohort (indices 4,6; depends on job 1)
#   3. hifiasm_meta_assembly_512g.sh — 512G cohort (indices 1,2,3,5; depends on job 1)
#   4. myloasm_assembly.sh          — assembles with myloasm (depends on job 1)
#
# Jobs 2-4 are submitted with --dependency=afterok:<conv_job_id>, so they
# only start after ALL tasks in the conversion array exit with code 0.
# This performs tool execution and hifiasm_meta memory-tier splitting in one
# submission pass, without waiting for runtime failures.
#
# Usage (run from the HPC project root):
#   bash code/scripts/enterococcus_diversity_III/submit_assemblies.sh

set -euo pipefail

HPC_PROJECT="/data1/xavierj/carlos/bsi_prediction"

# Submit the BAM-to-FASTQ conversion job
echo "Submitting bam_to_fastq.sh..."
CONV_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    "${HPC_PROJECT}/code/scripts/enterococcus_diversity_III/bam_to_fastq.sh" \
    | awk '{print $NF}')
echo "  Conversion job ID: ${CONV_JID}"

# Submit both assemblers with afterok dependency on ALL conversion tasks
echo "Submitting hifiasm_meta_assembly.sh [256G cohort] (depends on ${CONV_JID})..."
HFM256_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    --dependency=afterok:${CONV_JID} \
    "${HPC_PROJECT}/code/scripts/enterococcus_diversity_III/hifiasm_meta_assembly.sh" \
    | awk '{print $NF}')
echo "  hifiasm_meta 256G job ID: ${HFM256_JID}"

echo "Submitting hifiasm_meta_assembly_512g.sh [512G cohort] (depends on ${CONV_JID})..."
HFM512_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    --dependency=afterok:${CONV_JID} \
    "${HPC_PROJECT}/code/scripts/enterococcus_diversity_III/hifiasm_meta_assembly_512g.sh" \
    | awk '{print $NF}')
echo "  hifiasm_meta 512G job ID: ${HFM512_JID}"

echo "Submitting myloasm_assembly.sh (depends on ${CONV_JID})..."
MYL_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    --dependency=afterok:${CONV_JID} \
    "${HPC_PROJECT}/code/scripts/enterococcus_diversity_III/myloasm_assembly.sh" \
    | awk '{print $NF}')
echo "  myloasm job ID: ${MYL_JID}"

echo ""
echo "Pipeline submitted successfully."
echo "  [1] Conversion : ${CONV_JID}  (running immediately)"
echo "  [2] hifiasm_meta 256G : ${HFM256_JID}  (indices 4,6; starts after ${CONV_JID})"
echo "  [3] hifiasm_meta 512G : ${HFM512_JID}  (indices 1,2,3,5; starts after ${CONV_JID})"
echo "  [4] myloasm          : ${MYL_JID}  (starts after ${CONV_JID})"
echo ""
echo "Monitor with: squeue -u pardodc"
