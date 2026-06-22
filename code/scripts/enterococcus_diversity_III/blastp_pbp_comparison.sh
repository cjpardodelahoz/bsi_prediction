#!/bin/bash
#
# blastp_pbp_comparison.sh
# Phase IV Prong 4c/4d — BLASTp pairwise comparison of extracted protein sequences
#
# For each per-gene FASTA produced by extract_pbp_proteins.py:
#   1. Use the ST18 hifiasm sequence as query reference
#   2. BLAST all sequences against each other (all-vs-all within gene)
#   3. Output detailed tabular format capturing mismatches
#
# Input:  analyses/enterococcus_diversity_III/class_a_pbp/*.faa
# Output: analyses/enterococcus_diversity_III/class_a_pbp/blastp/{gene}_results.tsv
#         analyses/enterococcus_diversity_III/class_a_pbp/blastp/{gene}_all_vs_all.tsv
#
# Usage:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/blastp_pbp_comparison.sh

#SBATCH --job-name=blastp_pbp
#SBATCH --mem=8G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/enterococcus_diversity_III/blastp_pbp_%j.err
#SBATCH --output=log/enterococcus_diversity_III/blastp_pbp_%j.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
source activate blast

PROJDIR=/data1/xavierj/carlos/bsi_prediction
INDIR="${PROJDIR}/analyses/enterococcus_diversity_III/class_a_pbp"
OUTDIR="${INDIR}/blastp"
mkdir -p "${OUTDIR}"

# BLAST output format: query, subject, pident, length, mismatch, gapopen, qstart, qend, sstart, send, evalue, bitscore, qlen, slen
OUTFMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"

echo "[INFO] Processing gene FASTA files in: ${INDIR}"
echo "[INFO] Output dir: ${OUTDIR}"

for FASTA in "${INDIR}"/*.faa; do
    GENE=$(basename "${FASTA}" .faa)
    N_SEQS=$(grep -c '^>' "${FASTA}" 2>/dev/null || echo 0)

    if [[ "${N_SEQS}" -lt 2 ]]; then
        echo "[SKIP] ${GENE}: only ${N_SEQS} sequence(s), skipping BLAST"
        continue
    fi

    echo "[INFO] ${GENE}: ${N_SEQS} sequences"

    # Build BLAST database from all sequences in this gene file
    DB="${OUTDIR}/${GENE}_db"
    makeblastdb \
        -in "${FASTA}" \
        -dbtype prot \
        -out "${DB}" \
        -title "${GENE}" \
        -logfile /dev/null

    # All-vs-all BLASTp (query = all, subject = all)
    # Use word_size=3, no filtering to be sensitive to short proteins
    blastp \
        -query "${FASTA}" \
        -db "${DB}" \
        -out "${OUTDIR}/${GENE}_all_vs_all.tsv" \
        -outfmt "${OUTFMT}" \
        -num_threads 8 \
        -max_hsps 1 \
        -max_target_seqs 100 \
        -evalue 1e-5 \
        -word_size 3 \
        -comp_based_stats 0

    N_PAIRS=$(wc -l < "${OUTDIR}/${GENE}_all_vs_all.tsv")
    echo "[INFO] ${GENE}: ${N_PAIRS} BLAST pairs written"
done

echo ""
echo "[DONE] BLASTp comparison complete"
echo "       Results in: ${OUTDIR}"
ls "${OUTDIR}"/*.tsv 2>/dev/null | wc -l | xargs -I{} echo "       {} result files"
