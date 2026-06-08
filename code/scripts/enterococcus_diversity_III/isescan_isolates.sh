#!/bin/bash
#
# isescan_isolates.sh
# Identify IS (Insertion Sequence) elements in Plasmidsaurus isolate assemblies
# using ISEScan. Runs in parallel with prokka_isolates.sh (no dependency).
#
# Uses the same header sanitization as prokka_isolates.sh so that seqIDs in
# the ISEScan TSV match the sequence IDs in Prokka GBK records — required by
# extract_pbp5_isolates.py to annotate IS elements in the neighborhood.
#
# Input:
#   analyses/enterococcus_diversity_III/isolate_genomes/cp{N}.fasta
#
# Output:
#   analyses/enterococcus_diversity_III/isescan_isolates/cp{N}/
#     {tmp.XXXXX}/cp{N}.fasta.tsv   (IS element table; used by extract_pbp5_isolates.py)
#     {tmp.XXXXX}/cp{N}.fasta.gff   (GFF3; for reference)
#     cp{N}.fasta.is.fna, cp{N}.fasta.orf.faa, ...
#
# Run after stage_isolate_assemblies.sh (can run in parallel with prokka_isolates.sh):
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/isescan_isolates.sh

#SBATCH --job-name=isescan_isolates
#SBATCH --array=1-12
#SBATCH --mem=16G
#SBATCH -c 4
#SBATCH --time=02:00:00
#SBATCH --error=log/enterococcus_diversity_III/isescan_isolates_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/isescan_isolates_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate isescan

PROJDIR=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/isolate_genomes"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/isescan_isolates"

# -----------------------------------------------------------------------
# 12-isolate manifest (cp22/27/28/29 absent — failed assemblies)
# -----------------------------------------------------------------------
LABELS=( cp18 cp19 cp20 cp21 cp23 cp24 cp25 cp26 cp30 cp31 cp32 cp33 )

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"

INPUT_FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
OUTDIR="${OUTBASE}/${LABEL}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}"
echo "[INFO] Input FASTA: ${INPUT_FASTA}"

[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input not found: ${INPUT_FASTA}" >&2; exit 1; }

# -----------------------------------------------------------------------
# Sanitize FASTA headers (identical logic to prokka_isolates.sh so seqIDs match)
# -----------------------------------------------------------------------
TMPDIR_LOCAL=$(mktemp -d)
SANITIZED_FASTA="${TMPDIR_LOCAL}/${LABEL}.fasta"
trap "rm -rf ${TMPDIR_LOCAL}" EXIT

python3 - <<PY
import re
with open("${INPUT_FASTA}") as fi, open("${SANITIZED_FASTA}", 'w') as fo:
    for line in fi:
        if line.startswith('>'):
            seqid = line[1:].strip().split()[0]
            seqid = re.sub(r'[^A-Za-z0-9_]', '_', seqid)
            seqid = seqid[:20]
            fo.write(f'>{seqid}\n')
        else:
            fo.write(line)
PY

echo "[INFO] Sanitized FASTA: ${SANITIZED_FASTA}"

# -----------------------------------------------------------------------
# Run ISEScan
# -----------------------------------------------------------------------
mkdir -p "${OUTDIR}"

isescan.py \
    --seqfile "${SANITIZED_FASTA}" \
    --output "${OUTDIR}" \
    --nthread 4

echo "[INFO] ISEScan complete for ${LABEL}"

# -----------------------------------------------------------------------
# Report results
# -----------------------------------------------------------------------
# ISEScan places the TSV in a temp-named subdir: {OUTDIR}/tmp.XXXXX/cp{N}.fasta.tsv
TSV=$(find "${OUTDIR}" -name "${LABEL}.fasta.tsv" 2>/dev/null | head -1)
if [[ -n "${TSV}" && -f "${TSV}" ]]; then
    N_IS=$(tail -n +2 "${TSV}" | wc -l)
    echo "[INFO] IS elements found: ${N_IS}"
    if [[ ${N_IS} -gt 0 ]]; then
        echo "[INFO] IS families:"
        tail -n +2 "${TSV}" | cut -f2 | sort | uniq -c | sort -rn
    fi
else
    echo "[WARN] TSV not found in ${OUTDIR} — ISEScan may have found no IS elements"
fi
