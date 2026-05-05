#!/bin/bash
#SBATCH --job-name=blast_pbp5_noncircular
#SBATCH --output=logs/blast_pbp5_noncircular_%A_%a.out
#SBATCH --error=logs/blast_pbp5_noncircular_%A_%a.err
#SBATCH --array=1-8
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1:00:00

# Search non-circular E. faecium contigs for copies of pbp5 not present
# on the main circular chromosome.
#
# Uses tblastn (protein query → nucleotide subjects) to find pbp5 in the
# linear (non-circular) contig FASTAs from all four patient samples and
# both assemblers (hifiasm_meta + myloasm).
#
# Query: pbp5 protein from 1044E hifiasm_meta Prokka annotation.
# Subject: {sample}/{assembler}_kraken_efaecium_linear.fasta
#
# Requires conda env: blast
#
# Submit after syncing code/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/blast_pbp5_contigs.sh

set -euo pipefail

source /home/pardodc/miniconda3/etc/profile.d/conda.sh
conda activate blast

# ── Paths ─────────────────────────────────────────────────────────────────────
PROJECT=/data1/xavierj/carlos/bsi_prediction
EFAECIUM=${PROJECT}/analyses/enterococcus_diversity_III/efaecium
PROKKA=${PROJECT}/analyses/enterococcus_diversity_III/prokka
OUT_ROOT=${PROJECT}/analyses/enterococcus_diversity_III/non_circular_pbp5
QUERY_DIR=${OUT_ROOT}/query
HITS_DIR=${OUT_ROOT}/blast_hits

mkdir -p "${PROJECT}/logs" "${QUERY_DIR}" "${HITS_DIR}"

# ── Array manifest (1-indexed): sample, assembler ────────────────────────────
SAMPLES=(
    ""
    "1044E" "1044E"
    "1044N" "1044N"
    "1179C" "1179C"
    "1179I" "1179I"
)
ASSEMBLERS=(
    ""
    "hifiasm_meta" "myloasm"
    "hifiasm_meta" "myloasm"
    "hifiasm_meta" "myloasm"
    "hifiasm_meta" "myloasm"
)

SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
ASSEMBLER="${ASSEMBLERS[$SLURM_ARRAY_TASK_ID]}"

echo "[$(date)] Array task ${SLURM_ARRAY_TASK_ID}: sample=${SAMPLE} assembler=${ASSEMBLER}"

# ── Extract pbp5 query (only needed once; guard with a lock-like check) ───────
QUERY_FAA="${QUERY_DIR}/pbp5_query.faa"
if [[ ! -s "${QUERY_FAA}" ]]; then
    REF_FAA="${PROKKA}/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.faa"
    # Extract the pbp5 protein (header matches "penicillin binding protein 2 prime")
    python3 - <<'PYEOF'
import sys
from pathlib import Path

faa_path = Path('/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III/prokka/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.faa')
out_path = Path('/data1/xavierj/carlos/bsi_prediction/analyses/enterococcus_diversity_III/non_circular_pbp5/query/pbp5_query.faa')

found = False
with open(faa_path) as fin, open(out_path, 'w') as fout:
    write_seq = False
    for line in fin:
        if line.startswith('>'):
            # Match "penicillin binding protein 2 prime" (pbp5)
            write_seq = 'penicillin binding protein 2 prime' in line
            if write_seq:
                fout.write(line)
                found = True
        elif write_seq:
            fout.write(line)

if not found:
    print('ERROR: pbp5 protein not found in FAA', file=sys.stderr)
    sys.exit(1)
print(f'pbp5 query written to {out_path}')
PYEOF
fi

# ── Locate linear FASTA ────────────────────────────────────────────────────────
# Pattern: {assembler}_kraken_efaecium_linear.fasta (myloasm may have extra suffixes)
LINEAR_FASTA=$(ls "${EFAECIUM}/${SAMPLE}/${ASSEMBLER}"*linear*.fasta 2>/dev/null | head -1)
if [[ -z "${LINEAR_FASTA}" ]]; then
    echo "[WARN] No linear FASTA found for ${SAMPLE}/${ASSEMBLER} – writing empty output"
    touch "${HITS_DIR}/${SAMPLE}_${ASSEMBLER}_pbp5.tsv"
    exit 0
fi
echo "[$(date)] Subject FASTA: ${LINEAR_FASTA}"

# ── Make BLAST database ────────────────────────────────────────────────────────
DBDIR="${HITS_DIR}/${SAMPLE}_${ASSEMBLER}_db"
mkdir -p "${DBDIR}"
makeblastdb -in "${LINEAR_FASTA}" -dbtype nucl -out "${DBDIR}/db" -title "${SAMPLE}_${ASSEMBLER}" -parse_seqids

# ── Run tblastn ────────────────────────────────────────────────────────────────
# Columns: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs
OUT_TSV="${HITS_DIR}/${SAMPLE}_${ASSEMBLER}_pbp5.tsv"
tblastn \
    -query "${QUERY_FAA}" \
    -db "${DBDIR}/db" \
    -out "${OUT_TSV}" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" \
    -evalue 1e-10 \
    -perc_identity 70 \
    -num_threads "${SLURM_CPUS_PER_TASK}"

N_HITS=$(wc -l < "${OUT_TSV}")
echo "[$(date)] tblastn hits: ${N_HITS} in ${OUT_TSV}"

echo "[$(date)] Done: ${SAMPLE} ${ASSEMBLER}"
