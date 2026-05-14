#!/bin/bash
#
# pileup_mlst_loci.sh
# Per-position base frequency calling at MLST loci using samtools mpileup.
# For each position, reports the count of each base (A, C, G, T) and depth.
# Positions with a minor allele at 5-95% are informative for detecting
# co-colonising strains.
#
# Array: 4 tasks (1044E, 1044N, 1179C, 1179I)
#
# Input:
#   analyses/enterococcus_diversity_III/mlst_allele_mapping/{sample}/{sample}_mlst.bam
#   analyses/enterococcus_diversity_III/mlst_allele_ref/mlst_loci.fasta
#
# Output per sample:
#   analyses/enterococcus_diversity_III/mlst_allele_mapping/{sample}/{sample}_mlst_pileup.tsv
#   Columns: locus  pos  ref  depth  A  C  G  T

#SBATCH --job-name=pileup_mlst
#SBATCH --array=1-4
#SBATCH --output=log/enterococcus_diversity_III/pileup_mlst_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/pileup_mlst_%A_%a.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate bowtie2

SAMPLES=(1044E 1044N 1179C 1179I)
SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"

PROJ="/data1/xavierj/carlos/bsi_prediction"
REF="${PROJ}/analyses/enterococcus_diversity_III/mlst_allele_ref/mlst_loci.fasta"
BAM="${PROJ}/analyses/enterococcus_diversity_III/mlst_allele_mapping/${SAMPLE}/${SAMPLE}_mlst.bam"
OUT="${PROJ}/analyses/enterococcus_diversity_III/mlst_allele_mapping/${SAMPLE}/${SAMPLE}_mlst_pileup.tsv"

[[ -f "${BAM}" ]]  || { echo "ERROR: BAM not found: ${BAM}"; exit 1; }
[[ -f "${REF}" ]]  || { echo "ERROR: Reference not found: ${REF}"; exit 1; }
[[ -f "${BAM}.bai" ]] || samtools index "${BAM}"

echo "[$(date)] Sample: ${SAMPLE}"
echo "[$(date)] Running samtools mpileup..."

# -a : output all positions (including zero-depth)
# -Q 20 : minimum base quality
# -q 20 : minimum mapping quality
# Output pileup columns: chrom pos ref depth bases quals
# awk parses the bases string to count A/C/G/T at each position
# . and , (forward/reverse match to ref) are tallied as the reference base
# ^ (read start) and $ (read end) markers are stripped; indels are stripped

printf "locus\tpos\tref\tdepth\tA\tC\tG\tT\n" > "${OUT}"

samtools mpileup -a -Q 20 -q 20 -f "${REF}" "${BAM}" | \
awk 'BEGIN { OFS="\t" }
{
    locus = $1; pos = $2; ref = toupper($3); depth = $4; bases = $5

    # Remove indel strings: +Nseq or -Nseq
    while (match(bases, /[+-][0-9]+/)) {
        n = substr(bases, RSTART+1, RLENGTH-1) + 0
        bases = substr(bases, 1, RSTART-1) substr(bases, RSTART+RLENGTH+n)
    }
    # Remove read-start marker (^X where X is mapq char)
    gsub(/\^./, "", bases)
    # Remove read-end marker
    gsub(/\$/, "", bases)

    A=0; C=0; G=0; T=0
    n = split(bases, b, "")
    for (i = 1; i <= n; i++) {
        c = b[i]
        if (c == "." || c == ",") {
            # match to reference
            if      (ref == "A") A++
            else if (ref == "C") C++
            else if (ref == "G") G++
            else if (ref == "T") T++
        } else if (c == "A" || c == "a") A++
        else if (c == "C" || c == "c") C++
        else if (c == "G" || c == "g") G++
        else if (c == "T" || c == "t") T++
    }
    print locus, pos, ref, depth, A, C, G, T
}' >> "${OUT}"

LINES=$(wc -l < "${OUT}")
echo "[$(date)] Pileup written: ${OUT} (${LINES} positions)"
echo "[$(date)] ${SAMPLE} done."
