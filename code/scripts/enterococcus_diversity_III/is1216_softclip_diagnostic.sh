#!/bin/bash
# is1216_softclip_diagnostic.sh
# For reads confined to the IS1216 body: do they have supplementary alignments
# (chromosomal multi-copy) or long soft clips (plasmid-derived)?

source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

PROJ=/data1/xavierj/carlos/bsi_prediction
BAM=$PROJ/analyses/enterococcus_diversity_III/minority_strains/1179I/1179I_dom.bam
CTGNAME="gnl|Prokka|EFM006_1"
IS_START=135104
IS_END=135914

echo "=== Step 1: Supplementary alignments at IS1216 region vs control ==="
echo -n "IS1216 (134000-137000) supplementary: "
samtools view -c -f 2048 "$BAM" "${CTGNAME}:134000-137000"
echo -n "Control (999000-1001000) supplementary: "
samtools view -c -f 2048 "$BAM" "${CTGNAME}:999000-1001000"

echo ""
echo "=== Step 2: Extract QNAMEs of confined reads (extend <100bp into either flank) ==="
samtools view -F 2308 "$BAM" "${CTGNAME}:134000-137000" > /tmp/is1216_region_reads.sam
awk -v is_start=$IS_START -v is_end=$IS_END '
{
    astart = $4
    cigar = $6
    ref_len = 0
    tmp = cigar
    while (match(tmp, /[0-9]+[MDN=X]/)) {
        ref_len += substr(tmp, RSTART, RLENGTH-1) + 0
        tmp = substr(tmp, RSTART+RLENGTH)
    }
    aend = astart + ref_len - 1
    left  = (is_start - astart > 0) ? is_start - astart : 0
    right = (aend - is_end > 0)     ? aend - is_end     : 0
    if (left < 100 && right < 100) print $1
}' /tmp/is1216_region_reads.sam | sort -u > /tmp/confined_qnames.txt
echo "Confined read count: $(wc -l < /tmp/confined_qnames.txt)"

echo ""
echo "=== Step 3: How many confined reads have a supplementary alignment elsewhere? ==="
# Search only the contig (whole chromosome) for supplementary alignments
samtools view -f 2048 "$BAM" "${CTGNAME}" | \
    awk 'FNR==NR { q[$1]=1; next } ($1 in q) { found[$1]=1 } END { print "Confined reads with supp. alignments: " length(found) }' \
    /tmp/confined_qnames.txt -

echo ""
echo "=== Step 4: Soft-clip profile of confined reads ==="
awk '
function get_clip(cig,    clip, tmp) {
    clip = 0
    tmp = cig
    while (match(tmp, /[0-9]+[SH]/)) {
        clip += substr(tmp, RSTART, RLENGTH-1) + 0
        tmp = substr(tmp, RSTART+RLENGTH)
    }
    return clip
}
{
    cigar = $6
    ref_len = 0
    tmp = cigar
    while (match(tmp, /[0-9]+[MDN=X]/)) {
        ref_len += substr(tmp, RSTART, RLENGTH-1) + 0
        tmp = substr(tmp, RSTART+RLENGTH)
    }
    astart = $4
    aend = astart + ref_len - 1
    left  = (IS_START - astart > 0) ? IS_START - astart : 0
    right = (aend - IS_END > 0)     ? aend - IS_END     : 0
    if (left < 100 && right < 100) {
        clip = get_clip(cigar)
        qlen = length($10)
        total++
        if (clip >= 2000) clip_2kb++
        if (clip >= 500)  clip_500++
        if (clip < 50)    clip_none++
        sum_clip += clip
        sum_len  += qlen
    }
}
END {
    print "Confined reads:             " total
    print "Mean query length:          " int(sum_len  / total) " bp"
    print "Mean soft/hard clip:        " int(sum_clip / total) " bp"
    print "With >=2kb clipped:         " clip_2kb " (" int(100*clip_2kb/total) "%)"
    print "With >=500bp clipped:       " clip_500 " (" int(100*clip_500/total) "%)"
    print "With <50bp clipped (none):  " clip_none " (" int(100*clip_none/total) "%)"
}' IS_START=$IS_START IS_END=$IS_END /tmp/is1216_region_reads.sam

echo "Done."
