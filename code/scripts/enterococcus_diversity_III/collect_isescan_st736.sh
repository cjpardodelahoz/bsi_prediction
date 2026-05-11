#!/usr/bin/env bash
#SBATCH --job-name=isescan_st736
#SBATCH --output=logs/isescan_st736_%j.out
#SBATCH --error=logs/isescan_st736_%j.err
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1

# Collect IS element copy counts from ISEScan TSVs across all ST736 genomes
# and a comparison set of other STs present in the public collection.
# Also runs ISEScan on EFM006_1 (our ST736 assembly) to include in comparison.

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
ISESCAN=$PROJ/analyses/efaecium_public/isescan
META=$PROJ/analyses/efaecium_public/final_genome_metadata.csv
OUT=$PROJ/analyses/enterococcus_diversity_III/isescan_comparison
mkdir -p "$OUT"

# Comparison STs: ST736 + common hospital/community lineages
# ST80 (n=357), ST78 (n=115), ST17 (n=89), ST18 (n=71), ST117 (n=79), ST412 (n=35)
COMP_STS="736 80 78 17 18 117 412"

echo "Collecting IS element copy counts per genome..."

# Output header
echo "accession,st,is_family,is_cluster,ncopy" > "$OUT/is_copies_per_genome.csv"

for st in $COMP_STS; do
    awk -F, -v s="$st" '$NF==s {print $1}' "$META" | while read acc; do
        TSV="$ISESCAN/${acc}/${acc}/${acc}.fna.tsv"
        if [[ ! -f "$TSV" ]]; then
            continue
        fi
        # Sum copies per IS family per genome (use ncopy4is col 7)
        # Also track individual cluster counts
        tail -n +2 "$TSV" | awk -v acc="$acc" -v st="$st" -F'\t' '
            {fam[$2]++; clust[$3]++}
            END {
                for (f in fam) printf "%s,%s,%s,,%d\n", acc, st, f, fam[f]
            }
        ' >> "$OUT/is_copies_per_genome.csv"
    done
done

echo "Done collecting IS counts."
echo "Output: $OUT/is_copies_per_genome.csv"
wc -l "$OUT/is_copies_per_genome.csv"

# Also run ISEScan on our EFM006_1 if not already done
EFM006_FNA=$PROJ/analyses/enterococcus_diversity_III/prokka/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna
OUR_ISESCAN=$PROJ/analyses/enterococcus_diversity_III/isescan/1179C__hifiasm_meta__s1_ctg000002c

if [[ ! -f "$OUR_ISESCAN/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna.tsv" ]]; then
    echo "Running ISEScan on EFM006_1..."
    source $(conda info --base)/etc/profile.d/conda.sh
    conda activate isescan 2>/dev/null || conda activate python3
    mkdir -p "$OUR_ISESCAN"
    isescan.py --seqfile "$EFM006_FNA" --output "$OUR_ISESCAN" --nthread 4
    echo "ISEScan complete."
else
    echo "ISEScan already done for EFM006_1."
fi

# Add EFM006_1 to the comparison table as ST736
TSV_OUR="$OUR_ISESCAN/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna.tsv"
if [[ -f "$TSV_OUR" ]]; then
    tail -n +2 "$TSV_OUR" | awk -F'\t' '
        {fam[$2]++}
        END {
            for (f in fam) printf "EFM006_1_our,736,%s,,%d\n", f, fam[f]
        }
    ' >> "$OUT/is_copies_per_genome.csv"
    echo "Added EFM006_1 to comparison."
fi

echo "Final line count:"
wc -l "$OUT/is_copies_per_genome.csv"
