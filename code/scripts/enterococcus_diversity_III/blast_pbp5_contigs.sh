#!/bin/bash
#SBATCH --job-name=blast_pbp5_full
#SBATCH --output=logs/blast_pbp5_full_%A_%a.out
#SBATCH --error=logs/blast_pbp5_full_%A_%a.err
#SBATCH --array=1-8
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00

# Search ALL contigs in each full assembly for copies of pbp5 not present
# on the main circular chromosome.
#
# Uses tblastn (protein query → nucleotide subjects) against the complete
# primary assembly FASTA (hifiasm_meta: asm.p_ctg.fasta; myloasm:
# assembly_primary.fa) for all four patient samples × both assemblers.
#
# After BLAST, hit contigs that correspond to known circular chromosomes
# (listed in all_circular_contigs/circular_manifest.tsv) are excluded.
# The remaining hit contig sequences are extracted with blastdbcmd and
# written to non_circular_pbp5/contigs/{tag}_pbp5_contigs.fasta for local
# post-processing.
#
# Query: pbp5 protein from 1044E hifiasm_meta Prokka annotation.
#
# Submit after syncing code/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/blast_pbp5_contigs.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate blast

# ── Paths ─────────────────────────────────────────────────────────────────────
PROJECT=/data1/xavierj/carlos/bsi_prediction
ASSEMBLY_ROOT=${PROJECT}/analyses/enterococcus_diversity_III/assembly
PROKKA=${PROJECT}/analyses/enterococcus_diversity_III/prokka
CIRCULAR_MANIFEST=${PROJECT}/analyses/enterococcus_diversity_III/all_circular_contigs/circular_manifest.tsv
OUT_ROOT=${PROJECT}/analyses/enterococcus_diversity_III/non_circular_pbp5
QUERY_DIR=${OUT_ROOT}/query
HITS_DIR=${OUT_ROOT}/blast_hits
CONTIGS_DIR=${OUT_ROOT}/contigs

mkdir -p "${PROJECT}/logs" "${QUERY_DIR}" "${HITS_DIR}" "${CONTIGS_DIR}"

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
TAG="${SAMPLE}_${ASSEMBLER}"

echo "[$(date)] Array task ${SLURM_ARRAY_TASK_ID}: sample=${SAMPLE} assembler=${ASSEMBLER}"

# ── Extract pbp5 query (guard: only written once; harmless race) ──────────────
QUERY_FAA="${QUERY_DIR}/pbp5_query.faa"
if [[ ! -s "${QUERY_FAA}" ]]; then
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

# ── Locate full assembly FASTA ────────────────────────────────────────────────
if [[ "${ASSEMBLER}" == "hifiasm_meta" ]]; then
    SUBJECT_FASTA="${ASSEMBLY_ROOT}/hifiasm_meta/${SAMPLE}/asm.p_ctg.fasta"
else
    SUBJECT_FASTA="${ASSEMBLY_ROOT}/myloasm/${SAMPLE}/assembly_primary.fa"
fi

if [[ ! -s "${SUBJECT_FASTA}" ]]; then
    echo "[ERROR] Full assembly FASTA not found: ${SUBJECT_FASTA}" >&2
    exit 1
fi
echo "[$(date)] Subject FASTA: ${SUBJECT_FASTA}"

# ── Make BLAST database ────────────────────────────────────────────────────────
DBDIR="${HITS_DIR}/${TAG}_db"
mkdir -p "${DBDIR}"
makeblastdb -in "${SUBJECT_FASTA}" -dbtype nucl -out "${DBDIR}/db" -title "${TAG}" -parse_seqids

# ── Run tblastn ────────────────────────────────────────────────────────────────
# Columns: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs
OUT_TSV="${HITS_DIR}/${TAG}_pbp5.tsv"
tblastn \
    -query "${QUERY_FAA}" \
    -db "${DBDIR}/db" \
    -out "${OUT_TSV}" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" \
    -evalue 1e-10 \
    -num_threads "${SLURM_CPUS_PER_TASK}"

N_HITS=$(wc -l < "${OUT_TSV}")
echo "[$(date)] tblastn total hits: ${N_HITS} in ${OUT_TSV}"

# ── Load circular contig IDs to exclude ────────────────────────────────────────
# circular_manifest.tsv columns: sample assembler contig_id length_bp filename
# (tab-separated, header on line 1)
CIRCULAR_IDS=$(awk -F'\t' -v s="${SAMPLE}" -v a="${ASSEMBLER}" \
    'NR>1 && $1==s && $2==a {print $3}' "${CIRCULAR_MANIFEST}")

# ── Filter hits: remove circular contigs, apply pident >= 70 and qcovs >= 80 ──
FILTERED_TSV="${HITS_DIR}/${TAG}_pbp5_filtered.tsv"

python3 - <<PYEOF
import sys

circular = set("""${CIRCULAR_IDS}""".strip().split('\n'))
circular.discard('')

kept   = []
seen   = set()
with open('${OUT_TSV}') as fh:
    for line in fh:
        parts = line.strip().split('\t')
        if len(parts) < 13:
            continue
        sseqid = parts[1]
        pident = float(parts[2])
        qcovs  = float(parts[12])
        # Skip known circular chromosomes
        if sseqid in circular:
            continue
        # Quality filters
        if pident < 70.0 or qcovs < 80.0:
            continue
        kept.append(line)
        seen.add(sseqid)

with open('${FILTERED_TSV}', 'w') as fh:
    fh.writelines(kept)

print(f"[filter] {len(seen)} unique non-circular hit contigs after filtering")
PYEOF

N_FILTERED=$(wc -l < "${FILTERED_TSV}")
echo "[$(date)] Filtered hits: ${N_FILTERED}"

# ── Extract unique hit contig sequences ────────────────────────────────────────
OUT_FASTA="${CONTIGS_DIR}/${TAG}_pbp5_contigs.fasta"
HIT_IDS_FILE="${HITS_DIR}/${TAG}_hit_ids.txt"
awk '{print $2}' "${FILTERED_TSV}" | sort -u > "${HIT_IDS_FILE}"

if [[ ! -s "${HIT_IDS_FILE}" ]]; then
    echo "[$(date)] No qualifying non-circular pbp5 hits for ${TAG}"
    > "${OUT_FASTA}"
else
    # Index the assembly FASTA (idempotent) and extract by ID
    source $(conda info --base)/etc/profile.d/conda.sh
    conda activate minimap2
    samtools faidx "${SUBJECT_FASTA}"
    xargs -a "${HIT_IDS_FILE}" samtools faidx "${SUBJECT_FASTA}" > "${OUT_FASTA}"
    N_CONTIGS=$(grep -c '^>' "${OUT_FASTA}" || true)
    echo "[$(date)] Extracted ${N_CONTIGS} contig(s) to ${OUT_FASTA}"
fi

echo "[$(date)] Done: ${SAMPLE} ${ASSEMBLER}"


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

source $(conda info --base)/etc/profile.d/conda.sh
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
makeblastdb -in "${LINEAR_FASTA}" -dbtype nucl -out "${DBDIR}/db" -title "${SAMPLE}_${ASSEMBLER}"

# ── Run tblastn ────────────────────────────────────────────────────────────────
# Columns: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs
OUT_TSV="${HITS_DIR}/${SAMPLE}_${ASSEMBLER}_pbp5.tsv"
tblastn \
    -query "${QUERY_FAA}" \
    -db "${DBDIR}/db" \
    -out "${OUT_TSV}" \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" \
    -evalue 1e-10 \
    -num_threads "${SLURM_CPUS_PER_TASK}"

N_HITS=$(wc -l < "${OUT_TSV}")
echo "[$(date)] tblastn hits: ${N_HITS} in ${OUT_TSV}"

echo "[$(date)] Done: ${SAMPLE} ${ASSEMBLER}"
