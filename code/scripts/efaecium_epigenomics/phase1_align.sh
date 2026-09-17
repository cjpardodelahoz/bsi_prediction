#!/bin/bash
#SBATCH --array=1-4
#SBATCH --mem=64G
#SBATCH -c 16
#SBATCH --time=12:00:00
#SBATCH --error=log/efaecium_epigenomics/phase1_align_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase1_align_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/pbmm2

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase1_samples.tsv
BAM_ROOT=data/reads/pacbio_trial/r84094_20251010_204426/1_B01/hifi_reads
BAM_PREFIX=m84094_251010_225445_s2.hifi_reads
EFAECIUM_DIR=analyses/enterococcus_diversity_III/efaecium
REF_DIR=analyses/efaecium_epigenomics/phase1/refs
OUT_DIR=analyses/efaecium_epigenomics/phase1/bams
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
BARCODE=$(echo "$LINE" | cut -f2)
PATIENT=$(echo "$LINE" | cut -f3)

IN_BAM=${BAM_ROOT}/${BAM_PREFIX}.${BARCODE}.bam
OUT_SAMPLE_DIR=${OUT_DIR}/${SAMPLE}
mkdir -p ${OUT_SAMPLE_DIR} ${REF_DIR}

echo "[$(date)] SAMPLE=${SAMPLE}  BARCODE=${BARCODE}  PATIENT=${PATIENT}"

# --- Step 1: Build patient-level combined reference (if absent) ---
COMBINED_REF=${REF_DIR}/patient${PATIENT}_combined.fasta

if [[ ! -f ${COMBINED_REF} ]]; then
    echo "[$(date)] Building combined reference for patient ${PATIENT}"
    if [[ ${PATIENT} == "1179" ]]; then
        cat ${EFAECIUM_DIR}/1179C/hifiasm_meta_circular_s0.ctg000001c.fasta \
            ${EFAECIUM_DIR}/1179C/hifiasm_meta_circular_s1.ctg000002c.fasta \
            > ${COMBINED_REF}.tmp && mv ${COMBINED_REF}.tmp ${COMBINED_REF}
    else
        cat ${EFAECIUM_DIR}/1044E/hifiasm_meta_circular_s10.ctg000011c.fasta \
            ${EFAECIUM_DIR}/1044N/hifiasm_meta_circular_s3.ctg000004c.fasta \
            > ${COMBINED_REF}.tmp && mv ${COMBINED_REF}.tmp ${COMBINED_REF}
    fi
    echo "[$(date)] Combined ref: $(grep -c '>' ${COMBINED_REF}) contigs"
else
    echo "[$(date)] Combined ref already exists: ${COMBINED_REF}"
fi

# --- Step 2: pbmm2 align (index is built on first call and cached as .mmi) ---
OUT_BAM=${OUT_SAMPLE_DIR}/${SAMPLE}_efaecium.bam

echo "[$(date)] Aligning ${IN_BAM} -> ${OUT_BAM}"
pbmm2 align \
    --preset HiFi \
    --sort \
    -j ${THREADS} \
    ${COMBINED_REF} \
    ${IN_BAM} \
    ${OUT_BAM}

samtools index ${OUT_BAM}

echo "[$(date)] Flagstat:"
samtools flagstat ${OUT_BAM}

# --- Step 3: mapQ classification BED ---
# Classifies each position as 'unique' (mapQ>=20 depth >=5) or 'shared' (mapQ0 depth >=5 but mapQ20 depth <5)
echo "[$(date)] Building mapQ classification BED"

TMPD=analyses/efaecium_epigenomics/phase1/tmp/${SAMPLE}_${SLURM_JOB_ID}
mkdir -p ${TMPD}

samtools depth -a -q 20 ${OUT_BAM} > ${TMPD}/d20.txt
samtools depth -a -q 0  ${OUT_BAM} > ${TMPD}/d0.txt

paste ${TMPD}/d0.txt <(awk '{print $3}' ${TMPD}/d20.txt) | \
    awk 'BEGIN{OFS="\t"} ($3 >= 5) {
        if ($4 >= 5) cls="unique"; else cls="shared";
        print $1, $2-1, $2, cls, $4, $3
    }' | \
    bgzip > ${OUT_SAMPLE_DIR}/${SAMPLE}_mapq_class.bed.gz

tabix -p bed ${OUT_SAMPLE_DIR}/${SAMPLE}_mapq_class.bed.gz

rm -rf ${TMPD}

echo "[$(date)] mapQ class BED:"
echo "  total positions (cov>=5): $(zcat ${OUT_SAMPLE_DIR}/${SAMPLE}_mapq_class.bed.gz | wc -l)"
echo "  unique:  $(zcat ${OUT_SAMPLE_DIR}/${SAMPLE}_mapq_class.bed.gz | awk '$4=="unique"' | wc -l)"
echo "  shared:  $(zcat ${OUT_SAMPLE_DIR}/${SAMPLE}_mapq_class.bed.gz | awk '$4=="shared"' | wc -l)"

echo "[$(date)] Done: ${SAMPLE}"
