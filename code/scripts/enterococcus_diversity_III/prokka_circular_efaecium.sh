#!/bin/bash
#
# prokka_circular_efaecium.sh
# Annotate the 9 GTDB-confirmed E. faecium circular chromosomes (>=2 Mb) with Prokka,
# using the E. faecium DO reference (CP003583.1) as a protein reference to propagate
# gene names (pbp5, psr, ftsW3, etc.) into the output GBK files.
#
# Pre-processing: myloasm FASTA headers contain long strings like
#   u444610ctg_len-2846990_circular-yes_depth-877-877-869_duplicated-no
# which exceed Prokka's 20-char sequence ID limit under --compliant.
# Each FASTA is sanitized to a temp file before annotation:
#   - first word of header extracted
#   - myloasm: truncated at "_len-"
#   - any remaining non-alphanumeric characters replaced with _
#
# Input:  analyses/enterococcus_diversity_III/efaecium/{sample}/{assembler}_circular_{contig_id}.fasta
# Output: analyses/enterococcus_diversity_III/prokka/{sample}__{assembler}__{safe_id}/
#           {prefix}.gbk  (main annotation output used downstream)
#           {prefix}.gff, {prefix}.faa, {prefix}.ffn, ...
#
# Run:
#   sbatch --chdir=/data1/xavierj/carlos/bsi_prediction \
#     /data1/xavierj/carlos/bsi_prediction/code/scripts/enterococcus_diversity_III/prokka_circular_efaecium.sh

#SBATCH --job-name=prokka_efaecium
#SBATCH --array=1-9
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/enterococcus_diversity_III/prokka_efaecium_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/prokka_efaecium_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
source activate prokka

PROJDIR=/data1/xavierj/carlos/bsi_prediction
EFAECIUM_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/efaecium"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/prokka"
REF_GBK="${PROJDIR}/misc_files/enterococcus_diversity/efaecium_DO.gbk"

# -----------------------------------------------------------------------
# 9-genome manifest (array index → genome metadata)
# -----------------------------------------------------------------------
# Index:      1              2           3              4           5                     6                     7           8                     9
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
LOCUS_TAGS=(  "EFM001" "EFM002" "EFM003" "EFM004" "EFM005" "EFM006" "EFM007" "EFM008" "EFM009" )

# -----------------------------------------------------------------------
# Resolve array task index (1-based → 0-based)
# -----------------------------------------------------------------------
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
SAMPLE="${SAMPLES[$IDX]}"
ASSEMBLER="${ASSEMBLERS[$IDX]}"
FASTA_NAME="${FASTA_NAMES[$IDX]}"
SAFE_ID="${SAFE_IDS[$IDX]}"
LOCUS_TAG="${LOCUS_TAGS[$IDX]}"

PREFIX="${SAMPLE}__${ASSEMBLER}__${SAFE_ID}"
INPUT_FASTA="${EFAECIUM_DIR}/${SAMPLE}/${FASTA_NAME}"
OUTDIR="${OUTBASE}/${PREFIX}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${PREFIX}"
echo "[INFO] Input FASTA: ${INPUT_FASTA}"

[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input FASTA not found or empty: ${INPUT_FASTA}" >&2; exit 1; }
[[ -s "${REF_GBK}" ]]    || { echo "[ERROR] Reference GBK not found: ${REF_GBK}" >&2; exit 1; }

# -----------------------------------------------------------------------
# Sanitize FASTA header: first word of >, truncate myloasm at _len-,
# replace non-alphanumeric (except _) with _
# -----------------------------------------------------------------------
TMPDIR_LOCAL=$(mktemp -d)
SANITIZED_FASTA="${TMPDIR_LOCAL}/${SAFE_ID}.fasta"
trap "rm -rf ${TMPDIR_LOCAL}" EXIT

python3 - <<PY
import re, sys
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
head -1 "${SANITIZED_FASTA}"

# -----------------------------------------------------------------------
# Run Prokka
# -----------------------------------------------------------------------
mkdir -p "${OUTDIR}"

prokka \
    --outdir "${OUTDIR}" \
    --force \
    --prefix "${PREFIX}" \
    --genus Enterococcus \
    --species faecium \
    --usegenus \
    --compliant \
    --addgenes \
    --locustag "${LOCUS_TAG}" \
    --proteins "${REF_GBK}" \
    --cpus 8 \
    "${SANITIZED_FASTA}"

echo "[INFO] Prokka complete for ${PREFIX}"
echo "[INFO] GBK: ${OUTDIR}/${PREFIX}.gbk"

# Verify pbp5 was annotated
if grep -q 'gene="pbp5"' "${OUTDIR}/${PREFIX}.gbk"; then
    echo "[INFO] pbp5 found in GBK ✓"
else
    echo "[WARN] pbp5 NOT found in GBK — check --proteins reference hit"
fi
