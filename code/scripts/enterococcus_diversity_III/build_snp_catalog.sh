#!/usr/bin/env bash
#SBATCH --job-name=snp_catalog
#SBATCH --output=logs/snp_catalog_%j.log
#SBATCH --time=2:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=8

# build_snp_catalog.sh
# Builds a per-patient catalog of inter-strain SNP positions by aligning the
# two known strain chromosomes (dominant vs minority) with minimap2 -ax asm5
# and calling variants with bcftools.  The catalog is used POST-HOC in Tier 2
# of the MAF analysis to annotate clusters already detected blindly in Tier 1.
#
# Patient 1044:
#   Dominant (novel, 1044E): 1044E__hifiasm_meta__s10_ctg000011c.fna
#   Minority (ST789, 1044N): 1044N__hifiasm_meta__s3_ctg000004c.fna
# Patient 1179:
#   Dominant (ST18, 1179C):  1179C__hifiasm_meta__s0_ctg000001c.fna
#   Minority (ST736, 1179C): 1179C__hifiasm_meta__s1_ctg000002c.fna
#
# Output:
#   analyses/enterococcus_diversity_III/minority_strains/snp_catalog/1044_inter_strain.vcf.gz
#   analyses/enterococcus_diversity_III/minority_strains/snp_catalog/1179_inter_strain.vcf.gz

set -uo pipefail
source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA=$PROJ/analyses/enterococcus_diversity_III/prokka
OUT=$PROJ/analyses/enterococcus_diversity_III/minority_strains/snp_catalog
mkdir -p "$OUT" "$PROJ/logs"

THREADS=${SLURM_CPUS_PER_TASK:-8}

build_catalog() {
  local patient=$1
  local label=$2
  local dom_fna=$3
  local min_fna=$4
  local outname=$5

  echo "[$(date)] Building SNP catalog: $label"
  echo "  Dominant ref (coordinate space): $dom_fna"
  echo "  Minority assembly (query):        $min_fna"

  local tmp_bam=$OUT/${outname}_asmmap.bam

  # Align minority assembly to dominant assembly (asm5 = high-identity, <5% div)
  minimap2 -ax asm5 -t "$THREADS" "$dom_fna" "$min_fna" \
    | samtools sort -@ 4 -o "$tmp_bam"
  samtools index "$tmp_bam"

  echo "[$(date)] Alignment stats for $label:"
  samtools flagstat "$tmp_bam"

  # Call variants (dominant = reference, minority = query reads)
  bcftools mpileup \
    --fasta-ref "$dom_fna" \
    --max-depth 100000 \
    --min-BQ 20 \
    --annotate FORMAT/AD \
    -O u \
    "$tmp_bam" \
  | bcftools call \
    -mv \
    --ploidy 1 \
    -O z \
    -o "$OUT/${outname}.vcf.gz"

  bcftools index -t "$OUT/${outname}.vcf.gz"

  local n_snps
  n_snps=$(bcftools stats "$OUT/${outname}.vcf.gz" \
    | grep '^SN' | grep 'number of SNPs' | awk '{print $NF}')
  echo "[$(date)] $label: $n_snps inter-strain SNPs"

  rm -f "$tmp_bam" "${tmp_bam}.bai"
}

# ── Patient 1044 ──────────────────────────────────────────────────────────────
# Forward: catalog in EFM001_1 space (novel dominant) — used for sample 1044E
build_catalog 1044 "1044 (novel ref / EFM001_1 coords)" \
  "$PROKKA/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.fna" \
  "$PROKKA/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.fna" \
  "1044_inter_strain"

# Reverse: catalog in EFM003_1 space (ST789 dominant) — used for sample 1044N
build_catalog 1044 "1044 (ST789 ref / EFM003_1 coords)" \
  "$PROKKA/1044N__hifiasm_meta__s3_ctg000004c/1044N__hifiasm_meta__s3_ctg000004c.fna" \
  "$PROKKA/1044E__hifiasm_meta__s10_ctg000011c/1044E__hifiasm_meta__s10_ctg000011c.fna" \
  "1044N_inter_strain"

# ── Patient 1179 ──────────────────────────────────────────────────────────────
# Forward: catalog in EFM005_1 space (ST18 dominant) — used for sample 1179C
build_catalog 1179 "1179 (ST18 ref / EFM005_1 coords)" \
  "$PROKKA/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna" \
  "$PROKKA/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna" \
  "1179_inter_strain"

# Reverse: catalog in EFM006_1 space (ST736 dominant) — used for sample 1179I
build_catalog 1179 "1179 (ST736 ref / EFM006_1 coords)" \
  "$PROKKA/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna" \
  "$PROKKA/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna" \
  "1179I_inter_strain"

echo "[$(date)] SNP catalog build complete."
