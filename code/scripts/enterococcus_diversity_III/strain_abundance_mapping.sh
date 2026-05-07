#!/usr/bin/env bash
#SBATCH --job-name=strain_abund
#SBATCH --output=logs/strain_abundance_%j.log
#SBATCH --time=4:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=16

# strain_abundance_mapping.sh
# Maps each timepoint's HiFi reads to a per-patient combined circular genome
# reference (hifiasm_meta only, full-length Prokka FASTAs) to estimate
# per-ST relative abundance.
#
# Patient 1044:
#   Reference: 1044E (novel) + 1044N (ST789) Prokka FASTAs (cat'd)
#   Reads: 1044E, 1044N
# Patient 1179:
#   Reference: 1179C ST18 + 1179C ST736 Prokka FASTAs (cat'd)
#   Reads: 1179C, 1179I
#
# Output (per patient, per sample):
#   analyses/enterococcus_diversity_III/strain_abundance/{patient}/{sample}_coverage.tsv
#   analyses/enterococcus_diversity_III/strain_abundance/{patient}/{sample}_flagstat.txt

set -u
source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA=$PROJ/analyses/enterococcus_diversity_III/prokka
READS=$PROJ/analyses/enterococcus_diversity_III/reads
OUT=$PROJ/analyses/enterococcus_diversity_III/strain_abundance
mkdir -p "$OUT/1044" "$OUT/1179" "$PROJ/logs"

THREADS=${SLURM_CPUS_PER_TASK:-16}

# ── Build per-patient combined references from full-length Prokka FASTAs ──────
# Patient 1044: novel (1044E hifiasm_meta) + ST789 (1044N hifiasm_meta)
REF_1044=$OUT/1044/1044_combined_ref.fasta
cat \
  "$PROKKA/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.fna" \
  "$PROKKA/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.fna" \
  > "$REF_1044"

# Patient 1179: ST18 (1179C hifiasm_meta s0) + ST736 (1179C hifiasm_meta s1)
REF_1179=$OUT/1179/1179_combined_ref.fasta
cat \
  "$PROKKA/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna" \
  "$PROKKA/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna" \
  > "$REF_1179"

echo "[$(date)] Combined reference sizes:"
conda run -n minimap2 samtools view /dev/null 2>/dev/null || true
grep -c '>' "$REF_1044" && wc -c < "$REF_1044"
grep -c '>' "$REF_1179" && wc -c < "$REF_1179"

# ── Map and compute coverage ──────────────────────────────────────────────────
map_sample() {
  local sample=$1
  local ref=$2
  local patient=$3
  local outdir=$OUT/$patient

  echo "[$(date)] Mapping $sample -> $patient combined reference"

  minimap2 -ax map-hifi -t "$THREADS" "$ref" "$READS/${sample}.fastq.gz" \
    | samtools sort -@ 4 -o "$outdir/${sample}.bam"

  samtools index "$outdir/${sample}.bam"

  # samtools coverage: per-contig stats (mean depth, breadth, mapped reads)
  samtools coverage "$outdir/${sample}.bam" \
    > "$outdir/${sample}_coverage.tsv"

  samtools flagstat "$outdir/${sample}.bam" \
    > "$outdir/${sample}_flagstat.txt"

  # Per-read mapq for cross-mapping audit (primary aligned reads only)
  # -F 2308 = exclude unmapped (4) + secondary (256) + supplementary (2048)
  samtools view -F 2308 "$outdir/${sample}.bam" \
    | awk -v s="$sample" 'BEGIN{OFS="\t"} {print s, $3, $5}' \
    > "$outdir/${sample}_mapq.tsv"

  echo "[$(date)] Done: $sample"
}

# Patient 1044
map_sample 1044E "$REF_1044" 1044
map_sample 1044N "$REF_1044" 1044

# Patient 1179
map_sample 1179C "$REF_1179" 1179
map_sample 1179I "$REF_1179" 1179

echo "[$(date)] All mappings complete."
echo "Results: $OUT"
