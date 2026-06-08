#!/bin/bash
# Temporary: FastANI comparison of isolate chromosomes vs both MAG references.
# Run on HPC after syncing.
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate fastani

PROJ=/data1/xavierj/carlos/bsi_prediction
PROKKA=${PROJ}/analyses/enterococcus_diversity_III/prokka
ISOL=${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes
ST18=${PROKKA}/1179C__hifiasm_meta__s0_ctg000001c/1179C__hifiasm_meta__s0_ctg000001c.fna
ST736=${PROKKA}/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna
TMPD=$(mktemp -d)
trap "rm -rf $TMPD" EXIT

for LABEL in cp18 cp19 cp20 cp21 cp23 cp24 cp25 cp26 cp30 cp31 cp32 cp33; do
    python3 - "${ISOL}/${LABEL}.fasta" "${TMPD}/${LABEL}.fna" <<'PYEOF'
import sys
src, dst = sys.argv[1], sys.argv[2]
best_hdr, best_seq, cur_hdr, cur_seq, best_len = None, [], None, [], -1
for line in open(src):
    line = line.rstrip()
    if line.startswith('>'):
        if cur_hdr:
            sl = sum(len(s) for s in cur_seq)
            if sl > best_len:
                best_len, best_hdr, best_seq = sl, cur_hdr, list(cur_seq)
        cur_hdr, cur_seq = line, []
    else:
        cur_seq.append(line)
if cur_hdr:
    sl = sum(len(s) for s in cur_seq)
    if sl > best_len:
        best_hdr, best_seq = cur_hdr, cur_seq
with open(dst, 'w') as fh:
    fh.write(best_hdr + '\n' + '\n'.join(best_seq) + '\n')
PYEOF
done

printf "isolate\tref_st\tfastANI\tfrag_mapped\tfrag_total\n"
for LABEL in cp18 cp19 cp20 cp21 cp23 cp24 cp25 cp26 cp30 cp31 cp32 cp33; do
    fastANI -q "${TMPD}/${LABEL}.fna" -r "$ST18"  -o /dev/stdout 2>/dev/null \
        | awk -v l="$LABEL" -v s="ST18"  '{printf "%s\t%s\t%.4f\t%s\t%s\n",l,s,$3,$4,$5}'
    fastANI -q "${TMPD}/${LABEL}.fna" -r "$ST736" -o /dev/stdout 2>/dev/null \
        | awk -v l="$LABEL" -v s="ST736" '{printf "%s\t%s\t%.4f\t%s\t%s\n",l,s,$3,$4,$5}'
done
