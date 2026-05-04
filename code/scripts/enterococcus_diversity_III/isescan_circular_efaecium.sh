#!/bin/bash
#
# isescan_circular_efaecium.sh
# Identify IS (Insertion Sequence) elements in the 9 GTDB-confirmed E. faecium
# circular chromosomes using ISEScan.
#
# Runs in parallel with prokka_circular_efaecium.sh (no dependency between them).
# Both scripts use the same header sanitization so the seqID in ISEScan output
# matches the sequence ID in the Prokka GBK — this is required for the downstream
# neighborhood extractor (extract_pbp5_neighborhood.py) to merge annotations.
#
# Input:  analyses/enterococcus_diversity_III/efaecium/{sample}/{assembler}_circular_{contig_id}.fasta
# Output: analyses/enterococcus_diversity_III/isescan/{sample}__{assembler}__{safe_id}/
#           {safe_id}.fasta.tsv   (IS element table; used by extract_pbp5_neighborhood.py)
#           {safe_id}.fasta.gff   (GFF3; for reference)
#           {safe_id}.fasta.is.fna, .orf.faa, etc.
#
# Run:
#   sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
#     /data1/xavierj/carlos/bsi_prediction/code/scripts/enterococcus_diversity_III/isescan_circular_efaecium.sh

#SBATCH --job-name=isescan_efaecium
#SBATCH --array=1-9
#SBATCH --mem=16G
#SBATCH -c 4
#SBATCH --time=01:30:00
#SBATCH --error=log/enterococcus_diversity_III/isescan_efaecium_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/isescan_efaecium_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate isescan

PROJDIR=/data1/xavierj/carlos/bsi_prediction
EFAECIUM_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/efaecium"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/isescan"

# -----------------------------------------------------------------------
# 9-genome manifest — identical to prokka_circular_efaecium.sh
# -----------------------------------------------------------------------
SAMPLES=(     "1044E"        "1044E"     "1044N"        "1044N"     "1179C"               "1179C"               "1179C"     "1179I"               "1179I"              )
ASSEMBLERS=(  "hifiasm_meta" "myloasm"   "hifiasm_meta" "myloasm"   "hifiasm_meta"        "hifiasm_meta"        "myloasm"   "hifiasm_meta"        "myloasm"            )
FASTA_NAMES=( "hifiasm_meta_circular_s10.ctg000011c.fasta"
              "myloasm_circular_u444610ctg_len-2846990_circular-yes_depth-877-877-869_duplicated-no.fasta"
              "hifiasm_meta_circular_s3.ctg000004c.fasta"
              "myloasm_circular_u856496ctg_len-2642665_circular-yes_depth-4598-4598-4519_duplicated-no.fasta"
              "hifiasm_meta_circular_s0.ctg000001c.fasta"
              "hifiasm_meta_circular_s1.ctg000002c.fasta"
              "myloasm_circular_u34442ctg_len-2835841_circular-yes_depth-4251-4249-4115_duplicated-no.fasta"
              "hifiasm_meta_circular_s1.ctg000002c.fasta"
              "myloasm_circular_u1202231ctg_len-2965970_circular-yes_depth-6287-6281-6169_duplicated-no.fasta" )
SAFE_IDS=(    "s10_ctg000011c"  "u444610ctg"  "s3_ctg000004c"  "u856496ctg"
              "s0_ctg000001c"   "s1_ctg000002c"  "u34442ctg"
              "s1_ctg000002c"   "u1202231ctg" )

# -----------------------------------------------------------------------
# Resolve array task index
# -----------------------------------------------------------------------
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
SAMPLE="${SAMPLES[$IDX]}"
ASSEMBLER="${ASSEMBLERS[$IDX]}"
FASTA_NAME="${FASTA_NAMES[$IDX]}"
SAFE_ID="${SAFE_IDS[$IDX]}"

PREFIX="${SAMPLE}__${ASSEMBLER}__${SAFE_ID}"
INPUT_FASTA="${EFAECIUM_DIR}/${SAMPLE}/${FASTA_NAME}"
OUTDIR="${OUTBASE}/${PREFIX}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${PREFIX}"
echo "[INFO] Input FASTA: ${INPUT_FASTA}"

[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input FASTA not found: ${INPUT_FASTA}" >&2; exit 1; }

# -----------------------------------------------------------------------
# Sanitize FASTA header (same logic as prokka_circular_efaecium.sh so
# seqIDs match between the two outputs)
# -----------------------------------------------------------------------
TMPDIR_LOCAL=$(mktemp -d)
SANITIZED_FASTA="${TMPDIR_LOCAL}/${SAFE_ID}.fasta"
trap "rm -rf ${TMPDIR_LOCAL}" EXIT

python3 - <<PY
import re
with open("${INPUT_FASTA}") as fi, open("${SANITIZED_FASTA}", 'w') as fo:
    for line in fi:
        if line.startswith('>'):
            seqid = line[1:].strip().split()[0]
            seqid = seqid.split('_len-')[0]
            seqid = re.sub(r'[^A-Za-z0-9_]', '_', seqid)
            fo.write(f'>{seqid}\n')
        else:
            fo.write(line)
PY

echo "[INFO] Sanitized FASTA written: ${SANITIZED_FASTA}"

# -----------------------------------------------------------------------
# Run ISEScan
# -----------------------------------------------------------------------
mkdir -p "${OUTDIR}"

isescan.py \
    --seqfile "${SANITIZED_FASTA}" \
    --output "${OUTDIR}" \
    --nthread 4

echo "[INFO] ISEScan complete for ${PREFIX}"

# Report results
TSV="${OUTDIR}/${SAFE_ID}.fasta.tsv"
if [[ -f "${TSV}" ]]; then
    N_IS=$(tail -n +2 "${TSV}" | wc -l)
    echo "[INFO] IS elements found: ${N_IS}"
    if [[ ${N_IS} -gt 0 ]]; then
        echo "[INFO] IS families:"
        tail -n +2 "${TSV}" | cut -f2 | sort | uniq -c | sort -rn
    fi
else
    echo "[WARN] TSV not found: ${TSV}"
fi
