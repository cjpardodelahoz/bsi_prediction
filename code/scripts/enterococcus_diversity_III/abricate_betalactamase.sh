#!/bin/bash
#
# abricate_betalactamase.sh
# Phase IV Prong 4b — Beta-lactamase screen
#
# Run abricate (CARD + NCBI) and AMRFinderPlus on:
#   - 9 hifiasm circular chromosome FNA files (NEW: not screened before)
#   - 9 full Plasmidsaurus isolate FNA files (re-screen with NCBI db; Phase IX-B had card only)
#
# Reports all findings as-is — genuine question about presence of beta-lactamases.
#
# Output: analyses/enterococcus_diversity_III/betalactamase_screen/
#
# Usage:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/abricate_betalactamase.sh

#SBATCH --job-name=abricate_bla
#SBATCH --array=1-18
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=00:30:00
#SBATCH --error=log/enterococcus_diversity_III/abricate_bla_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/abricate_bla_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"

PROJDIR=/data1/xavierj/carlos/bsi_prediction
OUTDIR="${PROJDIR}/analyses/enterococcus_diversity_III/betalactamase_screen"
mkdir -p "${OUTDIR}"

# -----------------------------------------------------------------------
# 18 genomes: 9 hifiasm chromosomes (indices 1-9) + 9 isolates (10-18)
# -----------------------------------------------------------------------

HIFIASM_PROKKA="${PROJDIR}/analyses/enterococcus_diversity_III/prokka"
ISOLATE_PROKKA="${PROJDIR}/analyses/enterococcus_diversity_III/prokka_isolates"

# Tags and FNA paths for hifiasm chromosomes (use prokka FNA for consistency)
HIFI_TAGS=(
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

ISOLATE_TAGS=( cp18 cp19 cp20 cp21 cp23 cp30 cp31 cp32 cp33 )

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))

if [[ $IDX -lt 9 ]]; then
    TAG="${HIFI_TAGS[$IDX]}"
    FNA="${HIFIASM_PROKKA}/${TAG}/${TAG}.fna"
    FAA="${HIFIASM_PROKKA}/${TAG}/${TAG}.faa"
    SHORT_TAG="${TAG}"
else
    ISO_IDX=$(( IDX - 9 ))
    TAG="${ISOLATE_TAGS[$ISO_IDX]}"
    FNA="${ISOLATE_PROKKA}/${TAG}/${TAG}.fna"
    FAA="${ISOLATE_PROKKA}/${TAG}/${TAG}.faa"
    SHORT_TAG="${TAG}"
fi

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${SHORT_TAG}"
echo "[INFO] FNA: ${FNA}"
[[ -s "${FNA}" ]] || { echo "[ERROR] FNA not found: ${FNA}" >&2; exit 1; }

# -----------------------------------------------------------------------
# abricate — CARD database
# -----------------------------------------------------------------------
source activate abricate

abricate --db card --quiet "${FNA}" > "${OUTDIR}/${SHORT_TAG}_card.tsv"
echo "[INFO] abricate CARD done: $(wc -l < "${OUTDIR}/${SHORT_TAG}_card.tsv") hits"

abricate --db ncbi --quiet "${FNA}" > "${OUTDIR}/${SHORT_TAG}_ncbi.tsv"
echo "[INFO] abricate NCBI done: $(wc -l < "${OUTDIR}/${SHORT_TAG}_ncbi.tsv") hits"

conda deactivate

# -----------------------------------------------------------------------
# AMRFinderPlus — nucleotide + protein mode (Enterococcus genus)
# -----------------------------------------------------------------------
source activate amrfinderplus

# amrfinder requires both nuc + protein for highest sensitivity
if [[ -s "${FAA}" ]]; then
    amrfinder \
        --nucleotide "${FNA}" \
        --protein "${FAA}" \
        --organism Enterococcus_faecium \
        --output "${OUTDIR}/${SHORT_TAG}_amrfinder.tsv" \
        --plus \
        --threads 4 2>/dev/null || \
    amrfinder \
        --nucleotide "${FNA}" \
        --organism Enterococcus_faecium \
        --output "${OUTDIR}/${SHORT_TAG}_amrfinder.tsv" \
        --plus \
        --threads 4
else
    amrfinder \
        --nucleotide "${FNA}" \
        --organism Enterococcus_faecium \
        --output "${OUTDIR}/${SHORT_TAG}_amrfinder.tsv" \
        --plus \
        --threads 4
fi

echo "[INFO] AMRFinderPlus done: $(wc -l < "${OUTDIR}/${SHORT_TAG}_amrfinder.tsv") hits"

conda deactivate
echo "[DONE] ${SHORT_TAG}"
