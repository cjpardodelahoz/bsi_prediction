#!/usr/bin/env bash
#
# submit_phase1.sh
# Submission wrapper for Phase I: assembly QC, read mapping, taxonomy, binning,
# bin classification, and bin quality assessment.
#
# Dependency chain:
#   1. seqkit_stats   — no dependency (reads existing assemblies)
#   2. map_reads      — no dependency (reads assemblies + reads)
#   3. kraken2_contigs — no dependency (reads assemblies)
#   4. vamb_binning   — depends on map_reads (needs sorted BAMs)
#   5. gtdbtk_bins    — depends on vamb_binning (needs bins)
#   6. checkm2_bins   — depends on vamb_binning (needs bins)
#
# Jobs 5 and 6 both depend on job 4 (vamb_binning), so they can run in parallel.
#
# Usage (run from local project root):
#   source hpc_helpers.sh && hpc-sync-submit code/scripts/enterococcus_diversity_III/submit_phase1.sh

set -euo pipefail

HPC_PROJECT="/data1/xavierj/carlos/bsi_prediction"
SCRIPTS="${HPC_PROJECT}/code/scripts/enterococcus_diversity_III"

echo "=== Phase I submission ==="
echo ""

# Job 1: seqkit_stats (no dependency)
echo "Submitting seqkit_stats.sh..."
SEQKIT_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    "${SCRIPTS}/seqkit_stats.sh" \
    | awk '{print $NF}')
echo "  seqkit_stats job ID: ${SEQKIT_JID}"

# Job 2: map_reads (no dependency, array 1-12)
echo "Submitting map_reads.sh..."
MAP_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    "${SCRIPTS}/map_reads.sh" \
    | awk '{print $NF}')
echo "  map_reads job ID: ${MAP_JID}"

# Job 3: kraken2_contigs (no dependency, array 1-12)
echo "Submitting kraken2_contigs.sh..."
KR2_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    "${SCRIPTS}/kraken2_contigs.sh" \
    | awk '{print $NF}')
echo "  kraken2_contigs job ID: ${KR2_JID}"

# Job 4: vamb_binning — depends on all map_reads tasks (array 1-12)
echo "Submitting vamb_binning.sh (depends on ${MAP_JID})..."
VAMB_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    --dependency=afterok:${MAP_JID} \
    "${SCRIPTS}/vamb_binning.sh" \
    | awk '{print $NF}')
echo "  vamb_binning job ID: ${VAMB_JID}"

# Job 5: gtdbtk_bins — depends on vamb_binning (array 1-12)
echo "Submitting gtdbtk_bins.sh (depends on ${VAMB_JID})..."
GTDB_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    --dependency=afterok:${VAMB_JID} \
    "${SCRIPTS}/gtdbtk_bins.sh" \
    | awk '{print $NF}')
echo "  gtdbtk_bins job ID: ${GTDB_JID}"

# Job 6: checkm2_bins — depends on vamb_binning (array 1-12)
echo "Submitting checkm2_bins.sh (depends on ${VAMB_JID})..."
CM2_JID=$(sbatch \
    --chdir="${HPC_PROJECT}" \
    --dependency=afterok:${VAMB_JID} \
    "${SCRIPTS}/checkm2_bins.sh" \
    | awk '{print $NF}')
echo "  checkm2_bins job ID: ${CM2_JID}"

echo ""
echo "=== Phase I pipeline submitted ==="
echo "  [1] seqkit_stats    : ${SEQKIT_JID}  (running immediately)"
echo "  [2] map_reads       : ${MAP_JID}      (running immediately, 12 tasks)"
echo "  [3] kraken2_contigs : ${KR2_JID}      (running immediately, 12 tasks)"
echo "  [4] vamb_binning    : ${VAMB_JID}     (12 tasks; starts after ${MAP_JID})"
echo "  [5] gtdbtk_bins     : ${GTDB_JID}     (12 tasks; starts after ${VAMB_JID})"
echo "  [6] checkm2_bins    : ${CM2_JID}      (12 tasks; starts after ${VAMB_JID})"
echo ""
echo "Monitor with: squeue -u pardodc"
echo "Storage:      df -h /data1/xavierj"
