#!/bin/bash
#
# ani_isolates_vs_mags.sh
# Whole-genome ANI comparison of each Plasmidsaurus isolate chromosome to
# the patient 1179 MAG chromosomes (ST18 = EFM005_1, ST736 = EFM006_1)
# using FastANI (Jain et al. 2018), the standard method for bacterial ANI.
#
# Plasmidsaurus assemblies contain chromosome + plasmid contigs; the largest
# contig (chromosome) is extracted before comparison to avoid plasmid
# sequences contaminating the whole-chromosome ANI.
#
# For each isolate, two comparisons are performed:
#   isolate chromosome  →  ST18 MAG  (1179C hifiasm_meta s0_ctg000001c)
#   isolate chromosome  →  ST736 MAG (1179C hifiasm_meta s1_ctg000002c)
#
# FastANI output columns: query | reference | ANI | frag_mapped | frag_total
# frag_mapped/frag_total × 3000 bp ≈ aligned genome fraction.
#
# Input:
#   analyses/enterococcus_diversity_III/isolate_genomes/cp{18..33}.fasta
#   analyses/enterococcus_diversity_III/prokka/1179C__hifiasm_meta__s0_ctg000001c/
#     1179C__hifiasm_meta__s0_ctg000001c.fna  (ST18 reference)
#   analyses/enterococcus_diversity_III/prokka/1179C__hifiasm_meta__s1_ctg000002c/
#     1179C__hifiasm_meta__s1_ctg000002c.fna  (ST736 reference)
#
# Output:
#   analyses/enterococcus_diversity_III/isolate_genomes/isolate_ani.tsv
#   Columns: isolate | ref_st | ref_label | fastANI_pct | frag_mapped | frag_total
#
# Run after mlst_isolates.sh (but can run in parallel):
#   source hpc_helpers.sh
#   hpc-submit code/scripts/enterococcus_diversity_III/ani_isolates_vs_mags.sh

#SBATCH --job-name=ani_isolates
#SBATCH --output=log/enterococcus_diversity_III/ani_isolates_%j.out
#SBATCH --error=log/enterococcus_diversity_III/ani_isolates_%j.err
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate fastani

PROJ=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes"
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka"
OUT_TSV="${ISOLATE_DIR}/isolate_ani.tsv"

REF_ST18="${PROKKA}/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna"
REF_ST736="${PROKKA}/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna"

# 12 valid cp labels (cp22/27/28/29 absent — failed assemblies)
LABELS=( cp18 cp19 cp20 cp21 cp23 cp24 cp25 cp26 cp30 cp31 cp32 cp33 )

[[ -s "${REF_ST18}"  ]] || { echo "[ERROR] ST18 reference not found: ${REF_ST18}" >&2; exit 1; }
[[ -s "${REF_ST736}" ]] || { echo "[ERROR] ST736 reference not found: ${REF_ST736}" >&2; exit 1; }

TMPD=$(mktemp -d)
trap "rm -rf ${TMPD}" EXIT

echo "[$(date)] Extracting chromosomes (largest contig per assembly)..."

for LABEL in "${LABELS[@]}"; do
    QUERY="${ISOLATE_DIR}/${LABEL}.fasta"
    [[ -s "${QUERY}" ]] || { echo "[SKIP] ${LABEL}: FASTA not found"; continue; }

    python3 - "${QUERY}" "${TMPD}/${LABEL}.fna" <<'PYEOF'
import sys
src, dst = sys.argv[1], sys.argv[2]
best_hdr, best_seq, cur_hdr, cur_seq, best_len = None, [], None, [], -1
for line in open(src):
    line = line.rstrip()
    if line.startswith('>'):
        if cur_hdr:
            sl = sum(len(s) for s in cur_seq)
            if sl > best_len:
                best_len, best_hdr, best_seq = sl, cur_hdr, list(cur_seq)
        cur_hdr, cur_seq = line, []
    else:
        cur_seq.append(line)
if cur_hdr:
    sl = sum(len(s) for s in cur_seq)
    if sl > best_len:
        best_hdr, best_seq = cur_hdr, cur_seq
with open(dst, 'w') as fh:
    fh.write(best_hdr + '\n' + '\n'.join(best_seq) + '\n')
print(f'[INFO] {sys.argv[1]}: chromosome {best_len:,} bp -> {sys.argv[2]}')
PYEOF
done

echo "[$(date)] Running FastANI..."

printf 'isolate\tref_st\tref_label\tfastANI_pct\tfrag_mapped\tfrag_total\n' > "${OUT_TSV}"

for LABEL in "${LABELS[@]}"; do
    CHROM="${TMPD}/${LABEL}.fna"
    [[ -s "${CHROM}" ]] || continue

    for REF_INFO in "ST18:${REF_ST18}:1179C_ST18_EFM005" "ST736:${REF_ST736}:1179C_ST736_EFM006"; do
        REF_ST="${REF_INFO%%:*}"
        REF_REST="${REF_INFO#*:}"
        REF_PATH="${REF_REST%%:*}"
        REF_LABEL="${REF_REST##*:}"

        ROW=$(fastANI -q "${CHROM}" -r "${REF_PATH}" -o /dev/stdout 2>/dev/null \
            | awk -v l="${LABEL}" -v rs="${REF_ST}" -v rl="${REF_LABEL}" \
                '{printf "%s\t%s\t%s\t%.4f\t%s\t%s", l, rs, rl, $3, $4, $5}')

        if [[ -z "${ROW}" ]]; then
            ROW="${LABEL}\t${REF_ST}\t${REF_LABEL}\tNA\tNA\tNA"
        fi

        printf '%s\n' "${ROW}" >> "${OUT_TSV}"
        echo "[$(date)]   ${LABEL} vs ${REF_ST}: ${ROW}"
    done
done

echo "[$(date)] Done. Output: ${OUT_TSV}"
