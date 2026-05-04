#!/bin/bash
#
# gtdbtk_all_circular.sh
# GTDB-Tk classification of all circular contigs >= 2 Mb (assembly-level, bin-free).
#
# Stages all per-contig FASTAs from all_circular_contigs/ into a flat input
# directory with unique sample-prefixed names, then runs GTDB-Tk classify_wf
# once on all contigs. This replaces the earlier bin-based approach (see
# archive/gtdbtk_circular_contigs.sh) which introduced contamination from
# mis-binned non-E. faecium contigs in the 1044E myloasm assembly.
#
# Input:  analyses/enterococcus_diversity_III/all_circular_contigs/
#           {sample}/{assembler}_{contig_id}.fasta
# Output: analyses/enterococcus_diversity_III/gtdb_circular/
#           gtdbtk.bac120.summary.tsv  (primary classification table)
#           classify/                  (full GTDB-Tk output tree)
#
# Filename format in staged dir: {sample}__{assembler}_{contig_id}.fna
# (double underscore separates sample from the rest for unambiguous parsing)
#
# Run after extract_all_circular_contigs.sh completes:
#   sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
#     /data1/xavierj/carlos/bsi_prediction/code/scripts/enterococcus_diversity_III/gtdbtk_all_circular.sh

#SBATCH --job-name=gtdbtk_all_circular
#SBATCH --mem=256G
#SBATCH -c 24
#SBATCH --time=04:00:00
#SBATCH --error=log/enterococcus_diversity_III/gtdbtk_all_circular_%j.err
#SBATCH --output=log/enterococcus_diversity_III/gtdbtk_all_circular_%j.out
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate gtdb

PROJDIR=/data1/xavierj/carlos/bsi_prediction
SRC_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/all_circular_contigs"
STAGE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/gtdb_circular/input_genomes"
OUT_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/gtdb_circular"
MASH_DB="/data1/xavierj/carlos/dbs/gtdbtk-2.4.1/db/gtdb_ref_sketch.msh"

mkdir -p "${STAGE_DIR}"

# Stage FASTAs with unique names: {sample}__{assembler}_{contig_id}.fna
# (double underscore allows unambiguous parsing: split on __ to get sample / rest)
echo "[INFO] Staging circular contig FASTAs..."
find "${SRC_DIR}" -type f -name '*.fasta' | sort | while read -r SRC; do
    SAMPLE=$(basename "$(dirname "${SRC}")")
    BASENAME=$(basename "${SRC}" .fasta)
    DEST="${STAGE_DIR}/${SAMPLE}__${BASENAME}.fna"
    cp "${SRC}" "${DEST}"
done

N_STAGED=$(find "${STAGE_DIR}" -name '*.fna' | wc -l)
echo "[INFO] Staged ${N_STAGED} genome files."
[[ ${N_STAGED} -gt 0 ]] || { echo "[ERROR] No FASTAs staged." >&2; exit 1; }

echo "[INFO] Running GTDB-Tk classify_wf on ${N_STAGED} genomes..."
gtdbtk classify_wf \
    --genome_dir "${STAGE_DIR}" \
    --out_dir "${OUT_DIR}" \
    --cpus 24 \
    --mash_db "${MASH_DB}" \
    --extension fna

echo "[INFO] GTDB-Tk complete."
SUMMARY="${OUT_DIR}/gtdbtk.bac120.summary.tsv"
if [[ -f "${SUMMARY}" ]]; then
    echo "[INFO] Summary (user_genome | classification | ani_closest_placement_reference):"
    cut -f1,2,6 "${SUMMARY}" | column -t
else
    echo "[WARN] Summary not found: ${SUMMARY}"
fi
