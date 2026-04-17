#!/usr/bin/env bash
#
# submit_assemblies.sh
# Submission wrapper for the PacBio HiFi assembly pipeline.
#
# Submits three SLURM array jobs in order:
#   1. bam_to_fastq.sh       — converts BAMs to FASTQs (6 tasks)
#   2. hifiasm_meta_assembly.sh — assembles with hifiasm_meta (depends on job 1)
#   3. myloasm_assembly.sh      — assembles with myloasm      (depends on job 1)
#
# Jobs 2 and 3 are submitted with --dependency=afterok:<conv_job_id>, so they
# only start after ALL tasks in the conversion array exit with code 0.
# Both assemblers run concurrently once the FASTQs are ready.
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
echo "Submitting hifiasm_meta_assembly.sh (depends on ${CONV_JID})..."
HFM_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    --dependency=afterok:${CONV_JID} \
    "${HPC_PROJECT}/code/scripts/enterococcus_diversity_III/hifiasm_meta_assembly.sh" \
    | awk '{print $NF}')
echo "  hifiasm_meta job ID: ${HFM_JID}"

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
echo "  [2] hifiasm_meta: ${HFM_JID}  (starts after all tasks of ${CONV_JID} succeed)"
echo "  [3] myloasm     : ${MYL_JID}  (starts after all tasks of ${CONV_JID} succeed)"
echo ""
echo "Monitor with: squeue -u pardodc"
