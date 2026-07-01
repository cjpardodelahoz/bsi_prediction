#!/usr/bin/env python3
"""Write / overwrite all patient-1044 SLURM scripts with correct content."""
from pathlib import Path

SCRIPTS_DIR = Path(__file__).parent

# --------------------------------------------------------------------------
# MLST
# --------------------------------------------------------------------------
MLST = """\
#!/bin/bash
#SBATCH --job-name=mlst_1044
#SBATCH --output=log/enterococcus_diversity_III/mlst_1044_%j.out
#SBATCH --error=log/enterococcus_diversity_III/mlst_1044_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate mlst

PROJ=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
OUT_TSV="${ISOLATE_DIR}/isolate_mlst.tsv"

LABELS=( cp4.2 cp8.2 cp10.2 cp12.2 cp14.2s cp16.2s cp14.2b cp16.2b )

echo "[$(date)] Running mlst on patient 1044 isolates..."
> "${OUT_TSV}"
for LABEL in "${LABELS[@]}"; do
    FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
    if [[ ! -s "${FASTA}" ]]; then
        echo "[ERROR] Not found: ${FASTA}" >&2; exit 1
    fi
    mlst --scheme efaecium "${FASTA}" >> "${OUT_TSV}"
    echo "[OK] ${LABEL}: $(tail -1 ${OUT_TSV} | cut -f3)"
done
echo "[$(date)] Done. Results: ${OUT_TSV}"
cat "${OUT_TSV}"
"""

# --------------------------------------------------------------------------
# ANI (uses Python via here-doc for largest contig extraction, same as 1179)
# --------------------------------------------------------------------------
ANI = """\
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
    fh.write(best_hdr + '\\n' + '\\n'.join(best_seq) + '\\n')
print(f'[INFO] {sys.argv[1]}: chromosome {best_len:,} bp -> {sys.argv[2]}')
PYEOF
done

printf 'isolate\\tref_st\\tref_label\\tfastANI_pct\\tfrag_mapped\\tfrag_total\\n' > "${OUT_TSV}"
echo "[$(date)] Running FastANI..."
for LABEL in "${LABELS[@]}"; do
    CHROM="${TMPD}/${LABEL}.fna"
    [[ -s "${CHROM}" ]] || continue
    for REF_INFO in "novelST:${REF_NOVELST}:1044E_novelST_EFM001" "ST789:${REF_ST789}:1044N_ST789_EFM003"; do
        REF_ST="${REF_INFO%%:*}"
        REF_REST="${REF_INFO#*:}"
        REF_PATH="${REF_REST%%:*}"
        REF_LABEL="${REF_REST##*:}"
        ROW=$(fastANI -q "${CHROM}" -r "${REF_PATH}" -o /dev/stdout 2>/dev/null \\
            | awk -v l="${LABEL}" -v rs="${REF_ST}" -v rl="${REF_LABEL}" \\
                '{printf "%s\\t%s\\t%s\\t%.4f\\t%s\\t%s", l, rs, rl, $3, $4, $5}')
        [[ -z "${ROW}" ]] && ROW="${LABEL}\\t${REF_ST}\\t${REF_LABEL}\\tNA\\tNA\\tNA"
        printf '%s\\n' "${ROW}" >> "${OUT_TSV}"
        echo "[$(date)]   ${LABEL} vs ${REF_ST}: ${ROW}"
    done
done
echo "[$(date)] Done. Output: ${OUT_TSV}"
"""

# --------------------------------------------------------------------------
# PROKKA (no embedded Python - uses sed for header sanitization)
# --------------------------------------------------------------------------
PROKKA = """\
#!/bin/bash
#SBATCH --job-name=prokka_1044
#SBATCH --array=1-8
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/enterococcus_diversity_III/prokka_1044_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/prokka_1044_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
source activate prokka

PROJDIR=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/prokka_isolates_1044"
REF_GBK="${PROJDIR}/misc_files/enterococcus_diversity/efaecium_DO.gbk"

LABELS=(    cp4.2    cp8.2    cp10.2    cp12.2    cp14.2s  cp16.2s  cp14.2b  cp16.2b  )
LOCUS_TAGS=(EFMCP42  EFMCP82  EFMCP102  EFMCP122  EFMCP142S EFMCP162S EFMCP142B EFMCP162B)

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"
LOCUS_TAG="${LOCUS_TAGS[$IDX]}"
INPUT_FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
OUTDIR="${OUTBASE}/${LABEL}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}  locus_tag=${LOCUS_TAG}"
[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input not found: ${INPUT_FASTA}" >&2; exit 1; }

TMPDIR_LOCAL=$(mktemp -d); trap "rm -rf ${TMPDIR_LOCAL}" EXIT
SANITIZED_FASTA="${TMPDIR_LOCAL}/${LABEL}.fasta"

# Sanitize FASTA headers: keep only first word, replace non-alnum/_  with _, truncate to 20 chars
awk '/^>/{
    hdr = substr($1, 2)
    gsub(/[^A-Za-z0-9_]/, "_", hdr)
    if (length(hdr) > 20) hdr = substr(hdr, 1, 20)
    print ">" hdr
    next
} { print }' "${INPUT_FASTA}" > "${SANITIZED_FASTA}"

echo "[INFO] Contig headers after sanitization:"
grep '^>' "${SANITIZED_FASTA}"

mkdir -p "${OUTDIR}"
prokka \\
    --outdir "${OUTDIR}" \\
    --force \\
    --prefix "${LABEL}" \\
    --genus Enterococcus \\
    --species faecium \\
    --usegenus \\
    --compliant \\
    --addgenes \\
    --locustag "${LOCUS_TAG}" \\
    --proteins "${REF_GBK}" \\
    --cpus 8 \\
    "${SANITIZED_FASTA}"

echo "[INFO] Prokka complete for ${LABEL}"
grep -q 'pbp5' "${OUTDIR}/${LABEL}.gbk" && echo "[INFO] pbp5 annotated: YES" || echo "[WARN] pbp5 NOT found"
N_CDS=$(grep -c 'CDS' "${OUTDIR}/${LABEL}.gff" 2>/dev/null || echo 0)
echo "[INFO] CDS count: ${N_CDS}"
"""

# --------------------------------------------------------------------------
# ISESCAN (no embedded Python - uses awk for header sanitization)
# --------------------------------------------------------------------------
ISESCAN = """\
#!/bin/bash
#SBATCH --job-name=isescan_1044
#SBATCH --array=1-8
#SBATCH --mem=16G
#SBATCH -c 4
#SBATCH --time=02:00:00
#SBATCH --error=log/enterococcus_diversity_III/isescan_1044_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/isescan_1044_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate isescan

PROJDIR=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/isescan_isolates_1044"

LABELS=( cp4.2 cp8.2 cp10.2 cp12.2 cp14.2s cp16.2s cp14.2b cp16.2b )
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"
INPUT_FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
OUTDIR="${OUTBASE}/${LABEL}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}"
[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input not found: ${INPUT_FASTA}" >&2; exit 1; }

TMPDIR_LOCAL=$(mktemp -d); trap "rm -rf ${TMPDIR_LOCAL}" EXIT
SANITIZED_FASTA="${TMPDIR_LOCAL}/${LABEL}.fasta"

# Sanitize FASTA headers (must match prokka header sanitization)
awk '/^>/{
    hdr = substr($1, 2)
    gsub(/[^A-Za-z0-9_]/, "_", hdr)
    if (length(hdr) > 20) hdr = substr(hdr, 1, 20)
    print ">" hdr
    next
} { print }' "${INPUT_FASTA}" > "${SANITIZED_FASTA}"

mkdir -p "${OUTDIR}"
isescan.py --seqfile "${SANITIZED_FASTA}" --output "${OUTDIR}" --nthread 4

echo "[INFO] ISEScan complete for ${LABEL}"
TSV=$(find "${OUTDIR}" -name "${LABEL}.fasta.tsv" 2>/dev/null | head -1)
if [[ -n "${TSV}" && -f "${TSV}" ]]; then
    N_IS=$(tail -n +2 "${TSV}" | wc -l)
    echo "[INFO] IS elements found: ${N_IS}"
    [[ ${N_IS} -gt 0 ]] && tail -n +2 "${TSV}" | cut -f2 | sort | uniq -c | sort -rn
else
    echo "[WARN] TSV not found in ${OUTDIR}"
fi
"""

# --------------------------------------------------------------------------
# ABRICATE
# --------------------------------------------------------------------------
ABRICATE = """\
#!/bin/bash
#SBATCH --job-name=abricate_1044
#SBATCH --output=log/enterococcus_diversity_III/abricate_1044_%j.out
#SBATCH --error=log/enterococcus_diversity_III/abricate_1044_%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate abricate

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA="${PROJ}/analyses/enterococcus_diversity_III/prokka_isolates_1044"
OUTDIR="${PROJ}/analyses/enterococcus_diversity_III/abricate_1044"
mkdir -p "${OUTDIR}"

LABELS=( cp4.2 cp8.2 cp10.2 cp12.2 cp14.2s cp16.2s cp14.2b cp16.2b )
DBS=( card vfdb plasmidfinder )

for LABEL in "${LABELS[@]}"; do
    FNA="${PROKKA}/${LABEL}/${LABEL}.fna"
    [[ -s "${FNA}" ]] || { echo "[ERROR] FNA not found: ${FNA}" >&2; exit 1; }
    echo "[INFO] Processing ${LABEL}..."
    for DB in "${DBS[@]}"; do
        OUT="${OUTDIR}/${LABEL}_${DB}.tsv"
        abricate --db "${DB}" --minid 80 --mincov 70 --quiet "${FNA}" > "${OUT}"
        HITS=$(grep -v '^#FILE' "${OUT}" | wc -l)
        echo "[INFO]   ${DB}: ${HITS} hits"
    done
done

FIRST_LABEL=cp4.2
CARD_MERGED="${OUTDIR}/all_card.tsv"
head -1 "${OUTDIR}/${FIRST_LABEL}_card.tsv" > "${CARD_MERGED}"
for LABEL in "${LABELS[@]}"; do
    tail -n +2 "${OUTDIR}/${LABEL}_card.tsv" >> "${CARD_MERGED}"
done

PF_MERGED="${OUTDIR}/all_plasmidfinder.tsv"
head -1 "${OUTDIR}/${FIRST_LABEL}_plasmidfinder.tsv" > "${PF_MERGED}"
for LABEL in "${LABELS[@]}"; do
    tail -n +2 "${OUTDIR}/${LABEL}_plasmidfinder.tsv" >> "${PF_MERGED}"
done

echo "[OK] Total CARD hits: $(tail -n +2 ${CARD_MERGED} | wc -l)"
echo "[DONE] Results in: ${OUTDIR}"
"""

# --------------------------------------------------------------------------
# STAGE (simplified, no associative array issues)
# --------------------------------------------------------------------------
STAGE = """\
#!/bin/bash
#SBATCH --job-name=stage_1044
#SBATCH --output=log/enterococcus_diversity_III/stage_1044_%j.out
#SBATCH --error=log/enterococcus_diversity_III/stage_1044_%j.err
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --partition=cpu

set -euo pipefail
PROJ=/data1/xavierj/carlos/bsi_prediction
SRC="${PROJ}/data/reads/fefe_1044/4Z3CX6_results"
DEST="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
mkdir -p "${DEST}"

echo "[$(date)] Staging 4Z3CX6 patient 1044 assemblies -> ${DEST}"

# samples 1,3 excluded (not E. faecium); format: "sample_N:label"
PAIRS=( "2:cp4.2" "4:cp8.2" "5:cp10.2" "6:cp12.2" "7:cp14.2s" "8:cp16.2s" "9:cp14.2b" "10:cp16.2b" )

N_COPIED=0
for PAIR in "${PAIRS[@]}"; do
    N="${PAIR%%:*}"; LABEL="${PAIR##*:}"
    FASTA="${SRC}/4Z3CX6_${N}_sample_${N}/4Z3CX6_${N}_sample_${N}_1_reference.fasta"
    if [[ ! -s "${FASTA}" ]]; then
        echo "[ERROR] Not found: ${FASTA}" >&2; exit 1
    fi
    cp "${FASTA}" "${DEST}/${LABEL}.fasta"
    echo "[OK] sample_${N} -> ${LABEL}.fasta"
    N_COPIED=$(( N_COPIED + 1 ))
done

echo "[$(date)] Done. Copied: ${N_COPIED}"
ls -lh "${DEST}/"
"""

scripts = {
    "stage_isolate_assemblies_1044.sh": STAGE,
    "mlst_isolates_1044.sh": MLST,
    "ani_isolates_vs_mags_1044.sh": ANI,
    "prokka_isolates_1044.sh": PROKKA,
    "isescan_isolates_1044.sh": ISESCAN,
    "abricate_isolates_1044.sh": ABRICATE,
}

for fname, content in scripts.items():
    path = SCRIPTS_DIR / fname
    path.write_text(content)
    print(f"Wrote {fname} ({len(content.splitlines())} lines)")

print("Done.")
