#!/usr/bin/env bash
#SBATCH --job-name=extract_mapq
#SBATCH --output=logs/extract_mapq_%j.log
#SBATCH --time=0:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4

# extract_mapq.sh
# Extracts per-read mapping quality (mapq) from existing BAMs produced by
# strain_abundance_mapping.sh.  Outputs a 3-column TSV per sample:
#   sample  contig_rname  mapq
# for all primary aligned reads (FLAG 4 = unmapped excluded).
# Used to audit cross-mapping between co-colonising STs.

set -u
source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
OUT=$PROJ/analyses/enterococcus_diversity_III/strain_abundance

for patient in 1044 1179; do
  for bam in "$OUT/$patient"/*.bam; do
    sample=$(basename "$bam" .bam)
    echo "[$(date)] Extracting mapq: $sample"
    # -F 2308 = exclude unmapped (4) + secondary (256) + supplementary (2048)
    samtools view -F 2308 "$bam" \
      | awk -v s="$sample" 'BEGIN{OFS="\t"} {print s, $3, $5}' \
      > "$OUT/$patient/${sample}_mapq.tsv"
    echo "[$(date)]   Written: $OUT/$patient/${sample}_mapq.tsv"
  done
done

echo "[$(date)] All mapq extractions complete."
