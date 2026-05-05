#!/bin/bash
#SBATCH --job-name=map_longreads_pbp5
#SBATCH --output=logs/map_longreads_pbp5_%A_%a.out
#SBATCH --error=logs/map_longreads_pbp5_%A_%a.err
#SBATCH --array=1-9
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00

# Map HiFi long reads to each circular E. faecium chromosome and extract
# per-genome depth + variants over the ±20 CDS pbp5 neighborhood window.
#
# Prerequisites (run locally first):
#   python3 code/scripts/enterococcus_diversity_III/extract_pbp5_reference_fasta.py
#   → produces analyses/enterococcus_diversity_III/neighborhood_references/neighborhood_coords.tsv
#
# Requires conda env: minimap2  (minimap2 >=2.28, samtools >=1.21, bcftools >=1.21)
#
# Submit after syncing code/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/map_longreads_pbp5.sh

set -euo pipefail

# ── Conda ────────────────────────────────────────────────────────────────────
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate minimap2
# conda activate is unreliable in non-interactive SLURM — resolve full paths
MINIMAP2_BIN="$(conda run -n minimap2 which minimap2)"
SAMTOOLS_BIN="$(conda run -n minimap2 which samtools)"
BCFTOOLS_BIN="$(conda run -n minimap2 which bcftools)"

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT=/data1/xavierj/carlos/bsi_prediction
PROKKA=${PROJECT}/analyses/enterococcus_diversity_III/prokka
READS=${PROJECT}/analyses/enterococcus_diversity_III/reads
COORDS=${PROJECT}/analyses/enterococcus_diversity_III/neighborhood_references/neighborhood_coords.tsv
OUT_ROOT=${PROJECT}/analyses/enterococcus_diversity_III/long_read_mapping

mkdir -p "${PROJECT}/logs"
mkdir -p "${OUT_ROOT}"

# ── Array manifest (1-indexed) ───────────────────────────────────────────────
PREFIXES=(
    ""   # placeholder so index 1 maps to array index 1
    "1044E__hifiasm_meta__s10_ctg000011c"
    "1044E__myloasm__u444610ctg"
    "1044N__hifiasm_meta__s3_ctg000004c"
    "1044N__myloasm__u856496ctg"
    "1179C__hifiasm_meta__s0_ctg000001c"
    "1179C__hifiasm_meta__s1_ctg000002c"
    "1179C__myloasm__u34442ctg"
    "1179I__hifiasm_meta__s1_ctg000002c"
    "1179I__myloasm__u1202231ctg"
)
SAMPLES=(
    ""
    "1044E"
    "1044E"
    "1044N"
    "1044N"
    "1179C"
    "1179C"
    "1179C"
    "1179I"
    "1179I"
)

PREFIX="${PREFIXES[$SLURM_ARRAY_TASK_ID]}"
SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"

echo "[$(date)] Array task ${SLURM_ARRAY_TASK_ID}: prefix=${PREFIX} sample=${SAMPLE}"

# ── References ────────────────────────────────────────────────────────────────
REF="${PROKKA}/${PREFIX}/${PREFIX}.fna"
READS_FILE="${READS}/${SAMPLE}.fastq.gz"

if [[ ! -f "${REF}" ]]; then
    echo "[ERROR] Reference not found: ${REF}" >&2; exit 1
fi
if [[ ! -f "${READS_FILE}" ]]; then
    echo "[ERROR] Reads not found: ${READS_FILE}" >&2; exit 1
fi

# ── Neighborhood window (look up from coords TSV) ────────────────────────────
# Expected columns (0-based header): prefix, sample, st, seqid, nbhd_start, nbhd_end, ...
REGION_LINE=$(awk -F'\t' -v p="${PREFIX}" 'NR>1 && $1==p {print}' "${COORDS}")
if [[ -z "${REGION_LINE}" ]]; then
    echo "[ERROR] Prefix not found in neighborhood_coords.tsv: ${PREFIX}" >&2; exit 1
fi

SEQID=$(echo "${REGION_LINE}"    | cut -f4)
NBHD_START=$(echo "${REGION_LINE}" | cut -f5)
NBHD_END=$(echo "${REGION_LINE}"   | cut -f6)
# Prokka FNA headers use gnl|Prokka|<seqid>; samtools uses 1-based, end-inclusive
SAM_START=$(( NBHD_START + 1 ))
REGION="gnl|Prokka|${SEQID}:${SAM_START}-${NBHD_END}"

echo "[$(date)] Neighborhood region: ${REGION}"

# ── Output paths ──────────────────────────────────────────────────────────────
OUT_DIR="${OUT_ROOT}/${PREFIX}"
mkdir -p "${OUT_DIR}"
BAM="${OUT_DIR}/${PREFIX}.sorted.bam"
DEPTH="${OUT_DIR}/${PREFIX}.depth.tsv.gz"
VCF="${OUT_DIR}/${PREFIX}.variants.vcf.gz"
SNP_TSV="${OUT_DIR}/${PREFIX}.variants.tsv.gz"

# ── Map: HiFi → full chromosome ───────────────────────────────────────────────
echo "[$(date)] Mapping with minimap2 (map-hifi) ..."
"${MINIMAP2_BIN}" -ax map-hifi -t "${SLURM_CPUS_PER_TASK}" \
    "${REF}" "${READS_FILE}" \
    | "${SAMTOOLS_BIN}" sort -@ 4 -o "${BAM}"
"${SAMTOOLS_BIN}" index "${BAM}"
echo "[$(date)] BAM written: ${BAM}"

# ── Depth over neighborhood window ────────────────────────────────────────────
echo "[$(date)] Computing per-base depth over ${REGION} ..."
"${SAMTOOLS_BIN}" depth -a -r "${REGION}" "${BAM}" \
    | gzip -c > "${DEPTH}"
echo "[$(date)] Depth written: ${DEPTH}"

# ── Variant calling over neighborhood window ──────────────────────────────────
echo "[$(date)] Calling variants over ${REGION} ..."
"${BCFTOOLS_BIN}" mpileup \
    -r "${REGION}" \
    -f "${REF}" \
    -Ou \
    --max-depth 10000 \
    --min-MQ 20 \
    "${BAM}" \
    | "${BCFTOOLS_BIN}" call -mv -Oz -o "${VCF}"
"${BCFTOOLS_BIN}" index -t "${VCF}"
echo "[$(date)] VCF written: ${VCF}"

# ── Simple SNP/indel table ─────────────────────────────────────────────────────
# Columns: CHROM, POS, REF, ALT, QUAL, DP (INFO/DP), AF (INFO/AF)
"${BCFTOOLS_BIN}" query \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\t%INFO/AF\n' \
    "${VCF}" \
    | gzip -c > "${SNP_TSV}"
echo "[$(date)] SNP table written: ${SNP_TSV}"

echo "[$(date)] Done: ${PREFIX}"
