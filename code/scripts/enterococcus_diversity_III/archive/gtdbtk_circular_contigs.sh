#!/bin/bash
#
# SUPERSEDED — 2025. This script ran GTDB-Tk on circular contigs extracted
# from VAMB E. faecium bins. It was replaced by gtdbtk_all_circular.sh after
# bin-level contamination was detected in the 1044E myloasm assembly.
# The new script operates on contigs extracted directly from raw assemblies.
# See: code/scripts/enterococcus_diversity_III/gtdbtk_all_circular.sh
#
# gtdbtk_circular_contigs.sh
# GTDB-Tk species classification of E. faecium circular contigs >= 2 Mb.
#
# GTDB-Tk classify_wf requires all input genomes to be in one directory.
# This script stages all 14 circular contig FASTAs into a flat staging
# directory (with sample/assembler info encoded in the filename), then
# runs classify_wf once.
#
# Input:  analyses/enterococcus_diversity_III/efaecium/{sample}/circular_contigs/*.fasta
# Output: analyses/enterococcus_diversity_III/gtdb_circular/
#           gtdbtk.bac120.summary.tsv  (main classification table)
#           classify/  (full GTDB-Tk output tree)
#
# Run: sbatch code/scripts/enterococcus_diversity_III/gtdbtk_circular_contigs.sh

#SBATCH --job-name=gtdbtk_circular
#SBATCH --mem=256G
#SBATCH -c 24
#SBATCH --time=04:00:00
#SBATCH --error=log/enterococcus_diversity_III/gtdbtk_circular_%j.err
#SBATCH --output=log/enterococcus_diversity_III/gtdbtk_circular_%j.out
#SBATCH --partition=cpu

set -euo pipefail

# ---------------------------------------------------------------------------
# Conda activation
# ---------------------------------------------------------------------------
source $(conda info --base)/etc/profile.d/conda.sh
conda activate gtdb

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJDIR=/data1/xavierj/carlos/bsi_prediction
EFAECIUM_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/efaecium"
STAGE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/gtdb_circular/input_genomes"
OUT_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/gtdb_circular"
MASH_DB="/data1/xavierj/carlos/dbs/gtdbtk-2.4.1/db/gtdb_ref_sketch.msh"
LOGDIR="${PROJDIR}/log/enterococcus_diversity_III"

mkdir -p "${STAGE_DIR}" "${LOGDIR}"

# ---------------------------------------------------------------------------
# Stage FASTAs: copy each circular contig FASTA into the flat input dir,
# prefixing the filename with {sample}__ so GTDB-Tk genome IDs are unique
# and traceable back to sample/assembler/bin/contig.
# ---------------------------------------------------------------------------
echo "[INFO] Staging circular contig FASTAs..."
find "${EFAECIUM_DIR}" -type f -name '*.fasta' -path '*/circular_contigs/*' | sort | while read -r SRC; do
    SAMPLE=$(echo "${SRC}" | sed 's|.*/efaecium/\([^/]*\)/.*|\1|')
    BASENAME=$(basename "${SRC}" .fasta)
    DEST="${STAGE_DIR}/${SAMPLE}__${BASENAME}.fna"
    cp "${SRC}" "${DEST}"
    echo "  staged: $(basename "${DEST}")"
done

N_STAGED=$(ls "${STAGE_DIR}"/*.fna 2>/dev/null | wc -l)
echo "[INFO] Staged ${N_STAGED} genome files."

if [[ ${N_STAGED} -eq 0 ]]; then
    echo "[ERROR] No FASTAs staged. Aborting." >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Run GTDB-Tk classify_wf
# ---------------------------------------------------------------------------
echo "[INFO] Running GTDB-Tk classify_wf on ${N_STAGED} genomes..."

gtdbtk classify_wf \
    --genome_dir "${STAGE_DIR}" \
    --out_dir "${OUT_DIR}" \
    --cpus 24 \
    --mash_db "${MASH_DB}" \
    --extension fna

echo "[INFO] GTDB-Tk complete. Output: ${OUT_DIR}"
echo ""

# ---------------------------------------------------------------------------
# Print the classification summary
# ---------------------------------------------------------------------------
SUMMARY="${OUT_DIR}/gtdbtk.bac120.summary.tsv"
if [[ -f "${SUMMARY}" ]]; then
    echo "[INFO] Classification summary (user_genome, classification, fastani_reference):"
    cut -f1,2,6 "${SUMMARY}" | column -t
else
    echo "[WARN] Expected summary file not found: ${SUMMARY}" >&2
fi
