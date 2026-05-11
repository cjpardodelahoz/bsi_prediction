#!/usr/bin/env bash
#SBATCH --job-name=is_positional
#SBATCH --output=logs/is_positional_%j.out
#SBATCH --error=logs/is_positional_%j.err
#SBATCH --time=02:00:00
#SBATCH --mem=12G
#SBATCH --cpus-per-task=4

# Positional IS conservation analysis
# For each of the 7 amplified IS loci in EFM006_1 (ST736), extract 1 kb flanking
# sequences on each side and BLAST against all 51 public ST736 genomes.
# At each hit, check if an IS element is in the ISEScan TSV within 2 kb on the
# same contig.
# Output: analyses/enterococcus_diversity_III/isescan_comparison/is_positional_conservation.tsv

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
EFM006_FNA=$PROJ/analyses/enterococcus_diversity_III/prokka/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna
META=$PROJ/analyses/efaecium_public/final_genome_metadata.csv
ISESCAN_BASE=$PROJ/analyses/efaecium_public/isescan
GENOMES_BASE=$PROJ/analyses/efaecium_public/genomes/fastas
OUT=$PROJ/analyses/enterococcus_diversity_III/isescan_comparison
mkdir -p "$OUT/blast" "$OUT/flanking_seqs" logs

source "$(conda info --base)/etc/profile.d/conda.sh"

# IS loci in EFM006_1 (positions on gnl|Prokka|EFM006_1 chromosome)
LABELS=(IS1216_135kb transposase_89kb IS66_1255kb IS116_1483kb IS30_1600kb transposase_1787kb IS4_1935kb)
IS_STARTS=(135179   89418   1254472  1482612  1599466  1787124  1935111)
IS_ENDS=(  135859   90590   1256019  1483862  1600425  1788416  1936019)

# ── Step 1: extract 1 kb flanks from EFM006_1 ─────────────────────────────────
conda activate hmmerseqkit
echo "=== Step 1: extracting flanking sequences ==="
for i in "${!LABELS[@]}"; do
    label="${LABELS[$i]}"
    is_s="${IS_STARTS[$i]}"
    is_e="${IS_ENDS[$i]}"
    left_s=$(( is_s - 1000 ))
    [[ $left_s -lt 1 ]] && left_s=1
    left_e=$(( is_s - 1 ))
    right_s=$(( is_e + 1 ))
    right_e=$(( is_e + 1000 ))
    seqkit subseq -r "${left_s}:${left_e}" "$EFM006_FNA" 2>/dev/null \
        | awk -v n="${label}_left" '/^>/{print ">"n; next}{print}' \
        > "$OUT/flanking_seqs/${label}_left.fa"
    seqkit subseq -r "${right_s}:${right_e}" "$EFM006_FNA" 2>/dev/null \
        | awk -v n="${label}_right" '/^>/{print ">"n; next}{print}' \
        > "$OUT/flanking_seqs/${label}_right.fa"
    echo "  $label done"
done

# ── Step 2: build combined ST736 FASTA ────────────────────────────────────────
echo "=== Step 2: building combined ST736 FASTA ==="
ST736_ACCS=$(awk -F, 'NR>1 && $NF=="736" {print $1}' "$META")
echo "ST736 genomes: $(echo "$ST736_ACCS" | wc -w)"

ST736_ALL="$OUT/blast/st736_all.fna"
> "$ST736_ALL"
for acc in $ST736_ACCS; do
    FNA="$GENOMES_BASE/${acc}.fna"
    if [[ -f "$FNA" ]]; then
        # Prepend "acc||" to contig IDs so BLAST sseqid = "acc||contig_id ..."
        awk -v acc="$acc" '/^>/{print ">" acc "||" substr($0,2); next}{print}' "$FNA" >> "$ST736_ALL"
    else
        echo "  MISSING: $acc"
    fi
done
seqkit stats "$ST736_ALL"

# ── Step 3: make BLAST nucleotide database ────────────────────────────────────
echo "=== Step 3: building BLAST database ==="
conda activate blast
makeblastdb -in "$ST736_ALL" -dbtype nucl -out "$OUT/blast/st736_db" 2>/dev/null
echo "BLAST db built."

# ── Step 4: BLAST each flanking sequence ─────────────────────────────────────
echo "=== Step 4: BLASTing flanking sequences ==="
BLAST_TSV="$OUT/blast/flanking_blast_hits.tsv"
echo -e "locus\tflank\tsseqid\tpident\tlength\tqlen\tsstart\tsend" > "$BLAST_TSV"
for i in "${!LABELS[@]}"; do
    label="${LABELS[$i]}"
    for flank in left right; do
        FA="$OUT/flanking_seqs/${label}_${flank}.fa"
        [[ -f "$FA" ]] || continue
        blastn \
            -query "$FA" \
            -db "$OUT/blast/st736_db" \
            -outfmt "6 qseqid sseqid pident length qlen sstart send" \
            -num_threads 4 \
            -perc_identity 90 \
            -qcov_hsp_perc 50 \
            -max_target_seqs 200 \
            2>/dev/null \
        | awk -v locus="$label" -v fl="$flank" \
            '{print locus"\t"fl"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7}' \
        >> "$BLAST_TSV"
    done
    echo "  $label done"
done
echo "Total BLAST hits: $(( $(wc -l < "$BLAST_TSV") - 1 ))"

# ── Step 5: check IS presence at each hit position ───────────────────────────
echo "=== Step 5: checking IS presence ==="
IS_OUT="$OUT/is_positional_conservation.tsv"
echo -e "locus\tflank\tgenome_acc\tcontig_id\tblast_mid\tis_nearby\tis_family\tis_dist_bp" > "$IS_OUT"

tail -n +2 "$BLAST_TSV" | while IFS=$'\t' read locus flank sseqid pident length qlen sstart send; do
    # sseqid = "GCF_acc||NZ_contig_id description" — BLAST truncates at first space
    # field 1 before "||" is the GCF acc; field 2 after "||" is the contig id
    acc="${sseqid%%||*}"
    contig="${sseqid#*||}"
    mid=$(( (sstart + send) / 2 ))

    TSV="$ISESCAN_BASE/${acc}/${acc}/${acc}.fna.tsv"
    if [[ ! -f "$TSV" ]]; then
        printf '%s\t%s\t%s\t%s\t%d\t0\t.\t.\n' "$locus" "$flank" "$acc" "$contig" "$mid" >> "$IS_OUT"
        continue
    fi

    nearest=$(tail -n +2 "$TSV" | awk -v contig="$contig" -v mid="$mid" -F'\t' '
        $1 == contig {
            is_mid = ($4 + $5) / 2
            dist = (is_mid > mid) ? (is_mid - mid) : (mid - is_mid)
            if (dist <= 2000) printf "%d\t%s\n", dist, $2
        }
    ' | sort -k1,1n | head -1)

    if [[ -n "$nearest" ]]; then
        dist="${nearest%%$'\t'*}"
        fam="${nearest##*$'\t'}"
        printf '%s\t%s\t%s\t%s\t%d\t1\t%s\t%s\n' "$locus" "$flank" "$acc" "$contig" "$mid" "$fam" "$dist" >> "$IS_OUT"
    else
        printf '%s\t%s\t%s\t%s\t%d\t0\t.\t.\n' "$locus" "$flank" "$acc" "$contig" "$mid" >> "$IS_OUT"
    fi
done

echo "=== Done ==="
wc -l "$IS_OUT"
echo "Output: $IS_OUT"
