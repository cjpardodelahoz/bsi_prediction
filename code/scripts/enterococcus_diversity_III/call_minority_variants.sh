#!/usr/bin/env bash
#SBATCH --job-name=call_maf
#SBATCH --output=logs/call_maf_%A_%a.log
#SBATCH --time=4:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --array=1-4

# call_minority_variants.sh
# Calls variants in each sample's single-reference BAM (from
# map_minority_strains.sh) and produces a per-position MAF table.
#
# Filters applied:
#   --max-depth 100000 : do not cap pileup (high depth samples)
#   --min-BQ 20        : base quality floor
#   NO --min-MQ        : minority-strain reads may map at mapq=0 (tied to
#                        dominant; we want them included)
#   DP >= 500          : depth floor (1% minority -> 5 reads; error -> 1.5)
#   AC >= 5            : minor allele count floor (removes single-error sites)
#   MAF >= 0.005       : 0.5% reporting floor (noise characterised at Tier 1)
#
# Output per sample:
#   minority_strains/{sample}/{sample}_dom_variants.vcf.gz(.tbi)
#   minority_strains/{sample}/{sample}_maf_table.tsv
#     columns: CHROM  POS  DP  REF_count  ALT_count  MAF

set -uo pipefail
source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA=$PROJ/analyses/enterococcus_diversity_III/prokka
OUT=$PROJ/analyses/enterococcus_diversity_III/minority_strains
mkdir -p "$PROJ/logs"

# ── Sample → dominant reference lookup (array index 1-4) ─────────────────────
declare -A SAMPLE_REF
SAMPLE_REF[1]="1044E $PROKKA/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.fna"
SAMPLE_REF[2]="1044N $PROKKA/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.fna"
SAMPLE_REF[3]="1179C $PROKKA/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna"
SAMPLE_REF[4]="1179I $PROKKA/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna"

IDX=${SLURM_ARRAY_TASK_ID:-1}
read -r SAMPLE REF <<< "${SAMPLE_REF[$IDX]}"

INDIR=$OUT/$SAMPLE
BAM=$INDIR/${SAMPLE}_dom.bam
VCF=$INDIR/${SAMPLE}_dom_variants.vcf.gz
MAF=$INDIR/${SAMPLE}_maf_table.tsv

echo "[$(date)] Array task $IDX: $SAMPLE"
echo "  BAM: $BAM"
echo "  REF: $REF"

if [[ ! -f "$BAM" ]]; then
  echo "ERROR: BAM not found: $BAM"
  exit 1
fi

# ── Variant calling ───────────────────────────────────────────────────────────
# NOTE: bcftools call -mv is NOT used here because it applies a haploid
# genotype likelihood model: any position where REF reads > ALT reads is called
# as REF and excluded by -v (variant-only). At 10-16% minority strain abundance,
# ~84-90% of reads are REF — so all minority-strain SNPs are discarded.
# Instead, we filter the mpileup pileup directly on the AD and DP FORMAT fields,
# which captures any position with sufficient depth and at least 5 ALT reads
# regardless of the REF/ALT balance.
echo "[$(date)] Running bcftools mpileup | view (AD/DP filter)..."
bcftools mpileup \
  --fasta-ref "$REF" \
  --max-depth 100000 \
  --min-BQ 20 \
  --annotate FORMAT/AD,FORMAT/DP \
  -O u \
  "$BAM" \
| bcftools view \
  -i 'FORMAT/DP[0]>=500 && FORMAT/AD[0:1]>=5' \
  -O z \
  -o "$VCF"

bcftools index -t "$VCF"

local_nvars=$(bcftools stats "$VCF" | grep '^SN' | grep 'number of records' | awk '{print $NF}')
echo "[$(date)] $SAMPLE: $local_nvars variant sites after DP>=500, AD[alt]>=5"

# ── Extract MAF table ─────────────────────────────────────────────────────────
# FORMAT/AD = allelic depths (ref,alt). Compute MAF = alt / (ref+alt).
# Apply MAF >= 0.005 (0.5%) floor.
echo "[$(date)] Extracting MAF table..."

printf 'CHROM\tPOS\tDP\tREF_count\tALT_count\tMAF\n' > "$MAF"

bcftools query \
  -f '%CHROM\t%POS\t%DP\t[%AD]\n' \
  "$VCF" \
| awk 'BEGIN{OFS="\t"} {
    chrom=$1; pos=$2; dp=$3; ad=$4
    split(ad, a, ",")
    ref=a[1]+0; alt=a[2]+0
    total=ref+alt
    if (total > 0) {
      maf = alt / total
      if (maf >= 0.005)
        print chrom, pos, dp, ref, alt, maf
    }
  }' >> "$MAF"

n_rows=$(wc -l < "$MAF")
echo "[$(date)] $SAMPLE MAF table: $((n_rows - 1)) positions (MAF >= 0.5%)"
echo "[$(date)] $SAMPLE done."
