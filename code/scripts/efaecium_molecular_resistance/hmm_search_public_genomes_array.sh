#!/bin/bash
#SBATCH --job-name=pbp1b_public_hmm_arr
#SBATCH --output=logs/pbp1b_public_hmm_arr_%A_%a.out
#SBATCH --error=logs/pbp1b_public_hmm_arr_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:15:00

# Phase III of efaecium_molecular_resistance.qmd — pbp1B lineage-allele survey
# across the full public E. faecium genome collection (17,495 genomes).
#
# Runs as a chunked SLURM array (CHUNK_SIZE genomes per task), searching each
# genome's own predicted-protein FASTA independently against the pbp1b.hmm
# profile -- no need to concatenate all genomes into one giant FASTA first
# (that approach was tried and aborted: a single hmmsearch over ~48M pooled
# ORFs was far slower and used resources far less efficiently than searching
# ~2,500-3,000 ORFs per genome across many small, parallel, minimal-resource
# tasks). Resources are intentionally minimal (1 cpu, 1G mem per task) since
# each per-genome hmmsearch is tiny and single-threaded.
#
# Per genome: hmmsearch --tblout, take the lowest-E-value hit (<= MAX_EVALUE),
# extract that ORF's full sequence with seqkit, and append it (renamed to the
# genome accession) to this task's partial output FASTA. Partial outputs are
# merged into the final pbp1B.faa after all tasks complete.
#
# Prerequisites:
#   analyses/efaecium_molecular_resistance/hmm/pbp1b.hmm (build_pbp1b_hmm.sh)
#   analyses/efaecium_molecular_resistance/public_survey/public_orf_faa_list.tsv
#   (make_public_orf_faa_list.sh)
#
# Submit (from local project root):
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_molecular_resistance/hmm_search_public_genomes_array.sh
# then, on HPC:
#   N=$(wc -l < analyses/efaecium_molecular_resistance/public_survey/public_orf_faa_list.tsv)
#   CHUNK=25
#   NTASKS=$(( (N + CHUNK - 1) / CHUNK ))
#   sbatch --array=1-${NTASKS}%100 --chdir=/data1/xavierj/carlos/bsi_prediction \
#       code/scripts/efaecium_molecular_resistance/hmm_search_public_genomes_array.sh
#
# After all tasks complete, merge:
#   cat analyses/efaecium_molecular_resistance/public_survey/chunks/*.faa \
#       > analyses/efaecium_molecular_resistance/public_survey/pbp1B.faa

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate hmmerseqkit

PROJECT=/data1/xavierj/carlos/bsi_prediction
HMM=${PROJECT}/analyses/efaecium_molecular_resistance/hmm/pbp1b.hmm
OUT=${PROJECT}/analyses/efaecium_molecular_resistance/public_survey
LIST=${OUT}/public_orf_faa_list.tsv
CHUNK_DIR=${OUT}/chunks
CHUNK_SIZE=25
MAX_EVALUE=1e-10

mkdir -p "${PROJECT}/logs" "${CHUNK_DIR}"

CHUNK_FAA="${CHUNK_DIR}/task_${SLURM_ARRAY_TASK_ID}.faa"
: > "${CHUNK_FAA}"

TMP=$(mktemp -d)
trap 'rm -rf "${TMP}"' EXIT

START=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK_SIZE + 1 ))
END=$(( SLURM_ARRAY_TASK_ID * CHUNK_SIZE ))

sed -n "${START},${END}p" "${LIST}" | while IFS=$'\t' read -r ACC FAA; do
    [[ -z "${ACC}" ]] && continue
    if [[ ! -s "${FAA}" ]]; then
        echo "[SKIP] Missing ORF FASTA for ${ACC}: ${FAA}" >&2
        continue
    fi

    hmmsearch --cpu 1 -E "${MAX_EVALUE}" --tblout "${TMP}/${ACC}.tbl" "${HMM}" "${FAA}" > /dev/null

    best=$(awk '!/^#/{print $5, $1}' "${TMP}/${ACC}.tbl" | sort -g -k1,1 | head -1 | awk '{print $2}')
    if [[ -z "${best}" ]]; then
        echo "[NO HIT] ${ACC}" >&2
        continue
    fi

    seq=$(seqkit grep -p "${best}" "${FAA}" | seqkit seq -s)
    printf '>%s\n%s\n' "${ACC}" "${seq}" >> "${CHUNK_FAA}"
done

echo "[$(date)] Task ${SLURM_ARRAY_TASK_ID} done (lines ${START}-${END})."
