#!/usr/bin/env bash
#SBATCH --job-name=is_all_copies
#SBATCH --output=logs/is_all_copies_%j.out
#SBATCH --error=logs/is_all_copies_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=8

# Positional conservation for ALL 145 IS element copies in EFM006_1 (ST736).
# Extracts 1 kb flanks for every IS locus, BLASTs against 51 public ST736 genomes
# (db already built by is_positional_conservation.sh), then checks ISEScan TSVs
# for IS presence within 2 kb of each BLAST hit (batch Python step).
#
# Outputs:
#   analyses/enterococcus_diversity_III/isescan_comparison/all_copies_blast_hits.tsv
#   analyses/enterococcus_diversity_III/isescan_comparison/is_all_copies_conservation.tsv

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
EFM006_FNA=$PROJ/analyses/enterococcus_diversity_III/prokka/1179C__hifiasm_meta__s1_ctg000002c/1179C__hifiasm_meta__s1_ctg000002c.fna
EFM006_TSV=$PROJ/analyses/enterococcus_diversity_III/isescan/1179C__hifiasm_meta__s1_ctg000002c/tmp.AOTa6XPcgi/s1_ctg000002c.fasta.tsv
ISESCAN_BASE=$PROJ/analyses/efaecium_public/isescan
META=$PROJ/analyses/efaecium_public/final_genome_metadata.csv
OUT=$PROJ/analyses/enterococcus_diversity_III/isescan_comparison
DB=$OUT/blast/st736_db   # built by is_positional_conservation.sh

mkdir -p "$OUT/all_copies_flanks" logs

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate hmmerseqkit

N_IS=$(( $(wc -l < "$EFM006_TSV") - 1 ))
echo "=== EFM006_1: $N_IS IS elements ==="

# ── Step 1: Extract 1 kb flanks for every IS element ─────────────────────────
echo "=== Step 1: extracting flanks ==="
FLANK_FA="$OUT/all_copies_flanks/all_is_flanks.fa"
> "$FLANK_FA"

tail -n +2 "$EFM006_TSV" | awk -F'\t' '{print NR"\t"$2"\t"$4"\t"$5}' | \
while IFS=$'\t' read idx fam is_s is_e; do
    label="${fam}_${is_s}"
    left_s=$(( is_s - 1000 )); [[ $left_s -lt 1 ]] && left_s=1
    left_e=$(( is_s - 1 ))
    right_s=$(( is_e + 1 ))
    right_e=$(( is_e + 1000 ))
    if [[ $left_e -ge $left_s ]]; then
        seqkit subseq -r "${left_s}:${left_e}" "$EFM006_FNA" 2>/dev/null | \
            awk -v n="${label}_L" '/^>/{print ">"n; next}{print}' >> "$FLANK_FA"
    fi
    seqkit subseq -r "${right_s}:${right_e}" "$EFM006_FNA" 2>/dev/null | \
        awk -v n="${label}_R" '/^>/{print ">"n; next}{print}' >> "$FLANK_FA"
done
echo "Flank sequences: $(grep -c '^>' "$FLANK_FA")"

# ── Step 2: BLAST all flanks against the existing ST736 database ─────────────
echo "=== Step 2: BLAST ==="
conda activate blast
BLAST_TSV="$OUT/all_copies_flanks/blast_hits.tsv"
echo -e "query\tsseqid\tpident\tlength\tqlen\tsstart\tsend" > "$BLAST_TSV"
blastn \
    -query "$FLANK_FA" \
    -db "$DB" \
    -outfmt "6 qseqid sseqid pident length qlen sstart send" \
    -num_threads 8 \
    -perc_identity 90 \
    -qcov_hsp_perc 50 \
    -max_target_seqs 200 \
    2>/dev/null >> "$BLAST_TSV"
echo "Total BLAST hits: $(( $(wc -l < "$BLAST_TSV") - 1 ))"

# ── Step 3: Batch-check ISEScan presence at every BLAST hit position ──────────
echo "=== Step 3: ISEScan presence check (Python batch) ==="
IS_OUT="$OUT/is_all_copies_conservation.tsv"
ST736_ACCS=$(awk -F, 'NR>1 && $NF=="736" {print $1}' "$META")

# Write a self-contained Python script to process everything at once
python3 << PYEOF
import os, csv, sys
from collections import defaultdict

isescan_base = "$ISESCAN_BASE"
blast_tsv    = "$BLAST_TSV"
out_tsv      = "$IS_OUT"
st736_accs   = set("""$ST736_ACCS""".split())

# Pre-load ISEScan data for all ST736 genomes (genome -> list of (contig, mid, family))
print("Loading ISEScan data for {} genomes...".format(len(st736_accs)), file=sys.stderr)
isescan = defaultdict(list)
for acc in st736_accs:
    tsv = os.path.join(isescan_base, acc, acc, acc + ".fna.tsv")
    if not os.path.exists(tsv):
        continue
    with open(tsv) as fh:
        next(fh)  # header
        for line in fh:
            f = line.rstrip().split("\t")
            if len(f) < 5:
                continue
            try:
                mid = (int(f[3]) + int(f[4])) / 2
                isescan[acc].append((f[0], mid, f[1]))
            except ValueError:
                pass
total_is = sum(len(v) for v in isescan.values())
print("Loaded {} IS records across {} genomes.".format(total_is, len(isescan)), file=sys.stderr)

# Process BLAST hits
with open(blast_tsv) as fh, open(out_tsv, "w") as out:
    out.write("query\tgenome_acc\tcontig_id\tblast_mid\tis_nearby\tis_family\tis_dist_bp\n")
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        sseqid = row["sseqid"]
        # sseqid = "GCF_acc||contig_id"
        if "||" not in sseqid:
            continue
        acc, contig = sseqid.split("||", 1)
        mid = (int(row["sstart"]) + int(row["send"])) // 2
        # Find nearest IS element on the same contig within 2 kb
        best_dist = None
        best_fam  = None
        for (c, is_mid, fam) in isescan.get(acc, []):
            if c != contig:
                continue
            d = abs(is_mid - mid)
            if d <= 2000 and (best_dist is None or d < best_dist):
                best_dist = int(d)
                best_fam  = fam
        if best_dist is not None:
            out.write("{}\t{}\t{}\t{}\t1\t{}\t{}\n".format(
                row["query"], acc, contig, mid, best_fam, best_dist))
        else:
            out.write("{}\t{}\t{}\t{}\t0\t.\t.\n".format(
                row["query"], acc, contig, mid))

print("Done.", file=sys.stderr)
PYEOF

echo "=== Complete ==="
wc -l "$IS_OUT"
echo "Output: $IS_OUT"
