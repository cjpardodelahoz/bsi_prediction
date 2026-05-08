#!/usr/bin/env bash
#SBATCH --job-name=map_minority
#SBATCH --output=logs/map_minority_%A_%a.log
#SBATCH --time=6:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=16
#SBATCH --array=1-4

# map_minority_strains.sh
# Maps each sample's HiFi reads to its dominant strain chromosome only
# (single reference) to enable minority variant calling against that background.
#
# Sample → dominant reference mapping:
#   1044E → 1044E novel (hifiasm_meta s10)
#   1044N → 1044N ST789 (hifiasm_meta s3)
#   1179C → 1179C ST18  (hifiasm_meta s0)
#   1179I → 1179I ST736 (hifiasm_meta s1, same assembly as 1179C s1)
#
# Output per sample:
#   analyses/enterococcus_diversity_III/minority_strains/{sample}/{sample}_dom.bam(.bai)
#   analyses/enterococcus_diversity_III/minority_strains/{sample}/{sample}_dom_coverage.tsv
#   analyses/enterococcus_diversity_III/minority_strains/{sample}/{sample}_dom_flagstat.txt

set -uo pipefail
source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA=$PROJ/analyses/enterococcus_diversity_III/prokka
READS=$PROJ/analyses/enterococcus_diversity_III/reads
OUT=$PROJ/analyses/enterococcus_diversity_III/minority_strains
mkdir -p "$PROJ/logs"

THREADS=${SLURM_CPUS_PER_TASK:-16}

# ── Sample → dominant reference lookup (array index 1-4) ─────────────────────
declare -A SAMPLE_REF
SAMPLE_REF[1]="1044E $PROKKA/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.fna"
SAMPLE_REF[2]="1044N $PROKKA/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.fna"
SAMPLE_REF[3]="1179C $PROKKA/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna"
SAMPLE_REF[4]="1179I $PROKKA/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna"

IDX=${SLURM_ARRAY_TASK_ID:-1}
read -r SAMPLE REF <<< "${SAMPLE_REF[$IDX]}"

OUTDIR=$OUT/$SAMPLE
mkdir -p "$OUTDIR"

echo "[$(date)] Array task $IDX: $SAMPLE -> $REF"
echo "[$(date)] Output dir: $OUTDIR"

# ── Map HiFi reads to dominant reference ─────────────────────────────────────
echo "[$(date)] Mapping $SAMPLE reads..."
minimap2 -ax map-hifi -t "$THREADS" "$REF" "$READS/${SAMPLE}.fastq.gz" \
  | samtools sort -@ 4 -o "$OUTDIR/${SAMPLE}_dom.bam"

samtools index "$OUTDIR/${SAMPLE}_dom.bam"

# ── Coverage and flagstat ─────────────────────────────────────────────────────
samtools coverage "$OUTDIR/${SAMPLE}_dom.bam" \
  > "$OUTDIR/${SAMPLE}_dom_coverage.tsv"

samtools flagstat "$OUTDIR/${SAMPLE}_dom.bam" \
  > "$OUTDIR/${SAMPLE}_dom_flagstat.txt"

echo "[$(date)] $SAMPLE done."
echo "[$(date)] Coverage:"
cat "$OUTDIR/${SAMPLE}_dom_coverage.tsv"
echo "[$(date)] Flagstat:"
cat "$OUTDIR/${SAMPLE}_dom_flagstat.txt"
