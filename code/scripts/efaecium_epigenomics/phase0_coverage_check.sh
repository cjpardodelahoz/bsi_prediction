#!/bin/bash
#SBATCH --array=1-4
#SBATCH --mem=32G
#SBATCH -c 16
#SBATCH --time=04:00:00
#SBATCH --error=log/efaecium_epigenomics/phase0_coverage_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase0_coverage_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

# --- Variable definitions ---
MANIFEST=misc_files/efaecium_epigenomics/phase0_samples.tsv
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
FASTQ=$(echo "$LINE"  | cut -f3)
FASTAS=$(echo "$LINE" | cut -f4)

OUT_DIR=analyses/efaecium_epigenomics/phase0/coverage/${SAMPLE}
SUMMARY=analyses/efaecium_epigenomics/phase0/coverage/phase0_summary.tsv
mkdir -p ${OUT_DIR}

echo "=== Task ${SLURM_ARRAY_TASK_ID}: ${SAMPLE} ==="

# --- Step 1: Build combined E. faecium reference ---
REF=${OUT_DIR}/${SAMPLE}_efaecium_ref.fasta
echo "$FASTAS" | tr ',' '\n' | xargs cat > ${REF}
samtools faidx ${REF}
echo "Reference built: $(grep -c '>' ${REF}) chromosome(s), $(awk '{sum+=$2} END{print sum}' ${REF}.fai) bp total"

# --- Step 2: Map host-depleted HiFi reads to E. faecium reference ---
# Note: using host-depleted FASTQs (no MM/ML tags) for coverage estimation only.
# Phase I methylation mapping will use the original BAMs with MM/ML tags via pbmm2.
minimap2 \
    -ax map-hifi \
    --secondary=no \
    -t ${SLURM_CPUS_PER_TASK} \
    ${REF} \
    ${FASTQ} \
  | samtools sort -@ 4 -m 4G -o ${OUT_DIR}/${SAMPLE}_mapped.bam

samtools index ${OUT_DIR}/${SAMPLE}_mapped.bam

# --- Step 3: Read statistics ---
samtools flagstat ${OUT_DIR}/${SAMPLE}_mapped.bam > ${OUT_DIR}/${SAMPLE}_flagstat.txt
TOTAL_READS=$(samtools view -c -F 2304 ${OUT_DIR}/${SAMPLE}_mapped.bam)
MAPPED_READS=$(samtools view -c -F 2308 ${OUT_DIR}/${SAMPLE}_mapped.bam)
echo "Total reads: ${TOTAL_READS}; Mapped to E. faecium: ${MAPPED_READS}"

# --- Step 4: Per-chromosome coverage stats ---
samtools coverage ${OUT_DIR}/${SAMPLE}_mapped.bam \
    > ${OUT_DIR}/${SAMPLE}_coverage.tsv

# Append one-line summary per chromosome to shared summary file
tail -n +2 ${OUT_DIR}/${SAMPLE}_coverage.tsv | while IFS=$'\t' read -r rname start end numreads covbases pct_cov meandepth meanbaseq meanmapq; do
    echo -e "${SAMPLE}\t${rname}\t${numreads}\t${covbases}\t${pct_cov}\t${meandepth}\t${meanbaseq}\t${meanmapq}"
done >> ${SUMMARY}

echo "Coverage stats written for ${SAMPLE}"

# --- Cleanup: remove BAM (large) once stats are captured ---
rm ${OUT_DIR}/${SAMPLE}_mapped.bam ${OUT_DIR}/${SAMPLE}_mapped.bam.bai
