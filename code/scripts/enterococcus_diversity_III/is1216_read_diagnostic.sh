#!/bin/bash
# is1216_read_diagnostic.sh
# Tests the plasmid-origin hypothesis for the IS1216 depth spike:
# compares read lengths and flank-spanning at IS1216 locus vs. a control region.

source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
BAM=$PROJ/analyses/enterococcus_diversity_III/minority_strains/1179I/1179I_dom.bam
CTGNAME="gnl|Prokka|EFM006_1"

# IS6/IS1216 full element boundaries (ISEScan isBegin/isEnd)
IS_START=135104
IS_END=135914
# Window to fetch reads (1kb either side)
FETCH_START=134000
FETCH_END=137000

echo "=== IS1216 locus (${IS_START}-${IS_END}): read count ==="
samtools view -c -F 2308 "$BAM" "${CTGNAME}:${FETCH_START}-${FETCH_END}"

echo ""
echo "=== IS1216 locus: read length distribution ==="
samtools view -F 2308 "$BAM" "${CTGNAME}:${FETCH_START}-${FETCH_END}" | \
  awk '{print length($10)}' | sort -n | \
  awk 'BEGIN{n=0;s=0} {a[n]=$1;n++;s+=$1} END{
    print "n=" n " mean=" int(s/n) " min=" a[0] " max=" a[n-1] " median=" a[int(n/2)]
  }'

echo ""
echo "=== IS1216 locus: read length histogram (1kb bins) ==="
samtools view -F 2308 "$BAM" "${CTGNAME}:${FETCH_START}-${FETCH_END}" | \
  awk '{print int(length($10)/1000)*1000}' | sort -n | uniq -c | \
  awk '{printf "  %5d bp: %d reads\n", $2, $1}'

echo ""
echo "=== IS1216 locus: how far do reads extend into flanking sequence? ==="
samtools view -F 2308 "$BAM" "${CTGNAME}:${FETCH_START}-${FETCH_END}" | \
  awk -v is_start=$IS_START -v is_end=$IS_END '
  {
    astart = $4
    cigar  = $6
    ref_len = 0
    while (match(cigar, /[0-9]+[MDN=X]/)) {
      ref_len += substr(cigar, RSTART, RLENGTH-1) + 0
      cigar    = substr(cigar, RSTART+RLENGTH)
    }
    aend = astart + ref_len - 1
    left  = (is_start - astart > 0) ? is_start - astart : 0
    right = (aend - is_end   > 0) ? aend - is_end       : 0
    total++
    if (left >= 2000 && right >= 2000) both_2kb++
    if (left >= 1000 && right >= 1000) both_1kb++
    if (left >= 500  && right >= 500)  both_500++
    if (left < 100   && right < 100)   inside_only++
  }
  END {
    print "total reads: " total
    print "spanning >2kb BOTH flanks: " both_2kb " (" int(100*both_2kb/total) "%)"
    print "spanning >1kb BOTH flanks: " both_1kb " (" int(100*both_1kb/total) "%)"
    print "spanning >500bp BOTH flanks: " both_500 " (" int(100*both_500/total) "%)"
    print "confined inside IS (<100bp either flank): " inside_only " (" int(100*inside_only/total) "%)"
  }'

echo ""
echo "=== Control locus ~1,000,000 bp (no depth spike): read length distribution ==="
samtools view -F 2308 "$BAM" "${CTGNAME}:999000-1001000" | \
  awk '{print length($10)}' | sort -n | \
  awk 'BEGIN{n=0;s=0} {a[n]=$1;n++;s+=$1} END{
    print "n=" n " mean=" int(s/n) " min=" a[0] " max=" a[n-1] " median=" a[int(n/2)]
  }'

echo ""
echo "=== Control locus: read length histogram (1kb bins) ==="
samtools view -F 2308 "$BAM" "${CTGNAME}:999000-1001000" | \
  awk '{print int(length($10)/1000)*1000}' | sort -n | uniq -c | \
  awk '{printf "  %5d bp: %d reads\n", $2, $1}'

echo "Done."
