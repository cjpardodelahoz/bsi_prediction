#!/bin/bash
# Stream the multi-GB compiled metagenome CGC/SignalP tables once, keeping only
# the Figure 1E samples that also have dbCAN abundance outputs.

set -euo pipefail

F1E_COUNTS="analyses/picrust_custom_traits/reference/figure1E_minimal/data/asv_counts.csv"
META_CGC="analyses/bacteroides_pul/metagenome_pul_summary/compiled_cgcs.tsv"
META_SIGNALP="analyses/bacteroides_pul/metagenome_pul_summary/compiled_signalp.tsv"
ABUND_DIR="analyses/bacteroides_pul/pul_prediction/abund"
OUTDIR="analyses/picrust_custom_traits/metagenome_validation/intermediate"

mkdir -p "${OUTDIR}"

# Samples present in both Figure 1E and the dbCAN abundance outputs
tail -n +2 "${F1E_COUNTS}" | cut -d, -f1 | sort -u > "${OUTDIR}/f1e_samples.txt"
ls "${ABUND_DIR}" | sort -u > "${OUTDIR}/abund_samples.txt"
comm -12 "${OUTDIR}/f1e_samples.txt" "${OUTDIR}/abund_samples.txt" > "${OUTDIR}/samples.txt"
echo "Overlap samples: $(wc -l < "${OUTDIR}/samples.txt")"

# CGC genes carrying a digestive family: sample, protein_id, n distinct GH/PL/CE families
awk -F'\t' -v OFS='\t' '
  FNR == NR { keep[$1] = 1; next }
  FNR == 1 { next }
  ($1 in keep) {
    s = $9; n = 0; split("", seen)
    while (match(s, /(GH|PL|CE)[0-9]+/)) {
      f = substr(s, RSTART, RLENGTH)
      if (!(f in seen)) { seen[f] = 1; n++ }
      s = substr(s, RSTART + RLENGTH)
    }
    if (n > 0) print $1, $5, n
  }
' "${OUTDIR}/samples.txt" "${META_CGC}" > "${OUTDIR}/cgc_digestive_genes.tsv" &

# SignalP-positive CGC proteins (any call other than OTHER): sample, protein_id
awk -F'\t' -v OFS='\t' '
  FNR == NR { keep[$1] = 1; next }
  FNR == 1 { next }
  ($1 in keep) && $3 != "OTHER" {
    split($2, a, "|")
    print $1, a[3]
  }
' "${OUTDIR}/samples.txt" "${META_SIGNALP}" > "${OUTDIR}/signalp_positive.tsv" &

wait
echo "cgc_digestive_genes rows: $(wc -l < "${OUTDIR}/cgc_digestive_genes.tsv")"
echo "signalp_positive rows: $(wc -l < "${OUTDIR}/signalp_positive.tsv")"
