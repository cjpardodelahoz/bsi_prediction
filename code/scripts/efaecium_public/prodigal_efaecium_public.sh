#!/bin/bash
#SBATCH --job-name=prodigal_efaecium_pub
#SBATCH --output=logs/prodigal_efaecium_pub_%A_%a.out
#SBATCH --error=logs/prodigal_efaecium_pub_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:15:00

# Fresh Prodigal ORF-calling for the Mills et al. + Grieshop/Behr et al.
# public genome additions (the core RefSeq subset already has ORFs available
# via the earlier prokka_efaecium_pub.sh run -- reused as-is, not re-called).
#
# Plain Prodigal (not Prokka) is used here deliberately: at this collection
# size (~15,585 genomes) full Prokka annotation (BLAST/HMM product typing,
# tRNA/rRNA scanning) would be far slower than needed just to get predicted
# protein sequences for downstream HMM identification. Prodigal alone gives
# the same underlying ORF calls in a fraction of the time.
#
# Runs as a chunked SLURM array (CHUNK_SIZE genomes per task) rather than one
# task per genome, both to stay under the cluster's MaxArraySize (10001) and
# to keep per-task scheduling overhead low for a task this fast/lightweight.
# Resources are intentionally minimal (1 cpu, 1G mem per task) since Prodigal
# is single-threaded with a small memory footprint.
#
# Prerequisite: run make_prodigal_genome_list.sh first to build the input
# list (analyses/efaecium_public/prodigal_genome_list.tsv).
#
# Submit (from local project root, after the genome list exists on HPC):
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_public/prodigal_efaecium_public.sh
# then patch --array before/at submission, e.g.:
#   N=$(wc -l < analyses/efaecium_public/prodigal_genome_list.tsv)
#   CHUNK=25
#   NTASKS=$(( (N + CHUNK - 1) / CHUNK ))
#   sbatch --array=1-${NTASKS}%100 --chdir=... code/scripts/efaecium_public/prodigal_efaecium_public.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate prokka  # bundles the standalone prodigal binary

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public
LIST=${ANA}/prodigal_genome_list.tsv
OUT_DIR=${ANA}/prodigal
CHUNK_SIZE=25

mkdir -p "${PROJECT}/logs" "${OUT_DIR}"

START=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK_SIZE + 1 ))
END=$(( SLURM_ARRAY_TASK_ID * CHUNK_SIZE ))

sed -n "${START},${END}p" "${LIST}" | while IFS=$'\t' read -r ACC FASTA; do
    [[ -z "${ACC}" ]] && continue
    if [[ -s "${OUT_DIR}/${ACC}.faa" ]]; then
        echo "[SKIP] Already done: ${ACC}"
        continue
    fi
    if [[ ! -s "${FASTA}" ]]; then
        echo "[SKIP] Missing fasta for ${ACC}: ${FASTA}" >&2
        continue
    fi
    prodigal -i "${FASTA}" -a "${OUT_DIR}/${ACC}.faa" -p single -q \
        || echo "[FAIL] ${ACC}" >&2
done

echo "[$(date)] Task ${SLURM_ARRAY_TASK_ID} done (lines ${START}-${END})."
