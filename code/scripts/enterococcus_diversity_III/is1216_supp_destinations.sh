#!/bin/bash
# is1216_supp_destinations.sh
# For reads confined to IS1216 body: where do their supplementary alignments go?
# If plasmid-origin: supplementary hits should cluster at other IS positions
# If chromosomal-multi-copy: supplementary hits should be distributed at unique positions

source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
BAM=$PROJ/analyses/enterococcus_diversity_III/minority_strains/1179I/1179I_dom.bam
CTGNAME="gnl|Prokka|EFM006_1"
IS_START=135104
IS_END=135914

# Get confined read QNAMEs (primary alignment confined within IS body)
samtools view -F 2308 "$BAM" "${CTGNAME}:134000-137000" \
  > /tmp/is1216_region.sam

awk -v is_start=$IS_START -v is_end=$IS_END '
{
    astart=$4; cigar=$6; ref_len=0; tmp=cigar
    while (match(tmp,/[0-9]+[MDN=X]/)) { ref_len+=substr(tmp,RSTART,RLENGTH-1)+0; tmp=substr(tmp,RSTART+RLENGTH) }
    aend=astart+ref_len-1
    left =(is_start-astart>0)?is_start-astart:0
    right=(aend-is_end>0)?aend-is_end:0
    if (left<100 && right<100) print $1
}' /tmp/is1216_region.sam | sort -u > /tmp/confined_qnames.txt

echo "Confined read count: $(wc -l < /tmp/confined_qnames.txt)"

echo ""
echo "=== Supplementary alignment positions for confined reads (1kb bins) ==="
echo "(top 40 positions by read count)"
# Fetch supplementary alignments genome-wide for these read names
samtools view -f 2048 "$BAM" "$CTGNAME" | \
  awk 'FNR==NR{q[$1]=1;next} ($1 in q) {print int($4/1000)*1000}' \
  /tmp/confined_qnames.txt - | \
  sort -n | uniq -c | sort -rn | head -40

echo ""
echo "=== For comparison: ISEScan IS element positions in EFM006_1 (1kb bins) ==="
awk -F"\t" 'NR>1 {print int($4/1000)*1000, $2}' \
  "$PROJ/analyses/enterococcus_diversity_III/efm006_isescan.tsv" | \
  sort -k1,1n | awk '{printf "  %8d kb: %s\n", $1/1000, $2}'

echo "Done."
