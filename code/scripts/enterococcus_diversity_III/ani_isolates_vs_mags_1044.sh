#!/bin/bash
#SBATCH --job-name=ani_1044
#SBATCH --output=log/enterococcus_diversity_III/ani_1044_%j.out
#SBATCH --error=log/enterococcus_diversity_III/ani_1044_%j.err
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate fastani

PROJ=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka"
OUT_TSV="${ISOLATE_DIR}/isolate_ani.tsv"

REF_NOVELST="${PROKKA}/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.fna"
REF_ST789="${PROKKA}/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.fna"

[[ -s "${REF_NOVELST}" ]] || { echo "[ERROR] novelST ref not found" >&2; exit 1; }
[[ -s "${REF_ST789}"   ]] || { echo "[ERROR] ST789 ref not found" >&2; exit 1; }

LABELS=( cp4.2 cp8.2 cp10.2 cp12.2 cp14.2s cp16.2s cp14.2b cp16.2b )
TMPD=$(mktemp -d); trap "rm -rf ${TMPD}" EXIT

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

printf 'isolate\tref_st\tref_label\tfastANI_pct\tfrag_mapped\tfrag_total\n' > "${OUT_TSV}"
echo "[$(date)] Running FastANI..."
for LABEL in "${LABELS[@]}"; do
    CHROM="${TMPD}/${LABEL}.fna"
    [[ -s "${CHROM}" ]] || continue
    for REF_INFO in "novelST:${REF_NOVELST}:1044E_novelST_EFM001" "ST789:${REF_ST789}:1044N_ST789_EFM003"; do
        REF_ST="${REF_INFO%%:*}"
        REF_REST="${REF_INFO#*:}"
        REF_PATH="${REF_REST%%:*}"
        REF_LABEL="${REF_REST##*:}"
        ROW=$(fastANI -q "${CHROM}" -r "${REF_PATH}" -o /dev/stdout 2>/dev/null \
            | awk -v l="${LABEL}" -v rs="${REF_ST}" -v rl="${REF_LABEL}" \
                '{printf "%s\t%s\t%s\t%.4f\t%s\t%s", l, rs, rl, $3, $4, $5}')
        [[ -z "${ROW}" ]] && ROW="${LABEL}\t${REF_ST}\t${REF_LABEL}\tNA\tNA\tNA"
        printf '%s\n' "${ROW}" >> "${OUT_TSV}"
        echo "[$(date)]   ${LABEL} vs ${REF_ST}: ${ROW}"
    done
done
echo "[$(date)] Done. Output: ${OUT_TSV}"
