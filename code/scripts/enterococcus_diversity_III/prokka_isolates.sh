#!/bin/bash
#
# prokka_isolates.sh
# Annotate Plasmidsaurus isolate assemblies with Prokka, using the E. faecium
# DO reference genome (CP003583.1) as a protein reference to propagate gene
# names (pbp5, psr, ftsW3, etc.) into the output GBK files.
#
# Follows the same approach as prokka_circular_efaecium.sh:
#   - Sanitize FASTA headers to ≤20 alphanumeric chars (Prokka --compliant)
#   - Run Prokka with genus/species flags and the DO reference protein set
#   - Verify pbp5 was annotated in the output GBK
#
# Input:
#   analyses/enterococcus_diversity_III/isolate_genomes/cp{N}.fasta
#
# Output:
#   analyses/enterococcus_diversity_III/prokka_isolates/cp{N}/cp{N}.gbk
#   analyses/enterococcus_diversity_III/prokka_isolates/cp{N}/cp{N}.fna
#   analyses/enterococcus_diversity_III/prokka_isolates/cp{N}/cp{N}.gff
#   ... (standard Prokka output files)
#
# Run after stage_isolate_assemblies.sh:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/prokka_isolates.sh

#SBATCH --job-name=prokka_isolates
#SBATCH --array=1-12
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/enterococcus_diversity_III/prokka_isolates_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/prokka_isolates_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
source activate prokka

PROJDIR=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/isolate_genomes"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/prokka_isolates"
REF_GBK="${PROJDIR}/misc_files/enterococcus_diversity/efaecium_DO.gbk"

# -----------------------------------------------------------------------
# 12-isolate manifest (cp22/27/28/29 absent — failed assemblies)
# Array index 1-12 → cp label
# -----------------------------------------------------------------------
LABELS=( cp18 cp19 cp20 cp21 cp23 cp24 cp25 cp26 cp30 cp31 cp32 cp33 )

# Locus tags: EFMCP18, EFMCP19, ..., EFMCP33 (gaps for failed assemblies)
LOCUS_TAGS=( EFMCP18 EFMCP19 EFMCP20 EFMCP21 EFMCP23 EFMCP24
             EFMCP25 EFMCP26 EFMCP30 EFMCP31 EFMCP32 EFMCP33 )

# -----------------------------------------------------------------------
# Resolve array task index (1-based → 0-based)
# -----------------------------------------------------------------------
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"
LOCUS_TAG="${LOCUS_TAGS[$IDX]}"

INPUT_FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
OUTDIR="${OUTBASE}/${LABEL}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}  locus_tag=${LOCUS_TAG}"
echo "[INFO] Input FASTA: ${INPUT_FASTA}"

[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input not found: ${INPUT_FASTA}" >&2; exit 1; }

# -----------------------------------------------------------------------
# Sanitize FASTA headers for Prokka --compliant (≤20 chars, alphanumeric+_)
# Plasmidsaurus headers: ">contig_1 length=... circular=true topology=circular"
# → sanitized to: "contig_1" (already ≤20 chars, no special chars)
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
            seqid = seqid[:20]  # truncate to Prokka --compliant limit
            fo.write(f'>{seqid}\n')
        else:
            fo.write(line)
PY

echo "[INFO] Sanitized FASTA: ${SANITIZED_FASTA}"
echo "[INFO] Contig headers:"
grep '^>' "${SANITIZED_FASTA}"

# -----------------------------------------------------------------------
# Run Prokka
# -----------------------------------------------------------------------
mkdir -p "${OUTDIR}"

prokka \
    --outdir "${OUTDIR}" \
    --force \
    --prefix "${LABEL}" \
    --genus Enterococcus \
    --species faecium \
    --usegenus \
    --compliant \
    --addgenes \
    --locustag "${LOCUS_TAG}" \
    --proteins "${REF_GBK}" \
    --cpus 8 \
    "${SANITIZED_FASTA}"

echo "[INFO] Prokka complete for ${LABEL}"
echo "[INFO] GBK: ${OUTDIR}/${LABEL}.gbk"

# -----------------------------------------------------------------------
# Verify pbp5 was annotated
# -----------------------------------------------------------------------
if grep -q 'pbp5' "${OUTDIR}/${LABEL}.gbk"; then
    echo "[INFO] pbp5 annotated: YES"
else
    echo "[WARN] pbp5 NOT found in GBK — check protein reference propagation"
fi

# -----------------------------------------------------------------------
# Summary stats
# -----------------------------------------------------------------------
N_CDS=$(grep -c 'CDS' "${OUTDIR}/${LABEL}.gff" 2>/dev/null || echo 0)
echo "[INFO] CDS count: ${N_CDS}"
