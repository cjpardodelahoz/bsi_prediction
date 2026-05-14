#!/bin/bash
#
# build_mlst_ref.sh
# Builds a 7-sequence Bowtie2 reference for pileup-based MLST strain analysis.
# One representative sequence (allele_1) is extracted per E. faecium MLST locus.
# This small reference (~3.5 kb total) enables efficient mapping and per-position
# base frequency calling via samtools mpileup.
#
# Approach: map all short reads to this reference, then at positions where two
# co-colonising strains carry different bases, reads from each strain contribute
# their respective base → minor allele frequency ≈ minor strain abundance.
#
# Output:
#   analyses/enterococcus_diversity_III/mlst_allele_ref/mlst_loci.fasta
#   analyses/enterococcus_diversity_III/mlst_allele_ref/mlst_loci.fasta.fai
#   analyses/enterococcus_diversity_III/mlst_allele_ref/mlst_loci.{bt2 index}

#SBATCH --job-name=build_mlst_ref
#SBATCH --output=log/enterococcus_diversity_III/build_mlst_ref_%j.out
#SBATCH --error=log/enterococcus_diversity_III/build_mlst_ref_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate bowtie2

PROJ="/data1/xavierj/carlos/bsi_prediction"
EFM_DB="/home/pardodc/mlst/db/pubmlst/efaecium"
OUT_DIR="${PROJ}/analyses/enterococcus_diversity_III/mlst_allele_ref"
FASTA="${OUT_DIR}/mlst_loci.fasta"

mkdir -p "${OUT_DIR}"
mkdir -p "${PROJ}/log/enterococcus_diversity_III"

LOCI=(adk atpA ddl gdh gyd pstS purK)

echo "[$(date)] Extracting allele_1 for each E. faecium MLST locus..."
> "${FASTA}"

for locus in "${LOCI[@]}"; do
    tfa="${EFM_DB}/${locus}.tfa"
    [[ -f "${tfa}" ]] || { echo "ERROR: missing ${tfa}"; exit 1; }
    # Extract first allele only; rename header to just the locus name
    awk -v locus="${locus}" '
        /^>/ { if (seen++) exit; printf ">%s\n", locus; next }
        { printf "%s", $0 }
        END { print "" }
    ' "${tfa}" >> "${FASTA}"
    bp=$(awk '/^>/{next}{printf "%s",$0}' "${FASTA}" | tail -c 0; \
         grep -A1 "^>${locus}$" "${FASTA}" | tail -1 | tr -d '\n' | wc -c)
    echo "[$(date)]   ${locus}: allele_1 extracted (${bp} bp)"
done

echo "[$(date)] Reference: $(grep -c '>' ${FASTA}) loci total"

# ── Build Bowtie2 index ──────────────────────────────────────────────────────
IDX="${OUT_DIR}/mlst_loci"
echo "[$(date)] Building Bowtie2 index..."
bowtie2-build --threads 4 "${FASTA}" "${IDX}"

# ── Build samtools FASTA index (needed for mpileup -f) ──────────────────────
samtools faidx "${FASTA}"

echo "[$(date)] Index ready: ${IDX}"
