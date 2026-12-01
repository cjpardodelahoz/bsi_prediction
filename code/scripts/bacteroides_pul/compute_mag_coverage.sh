#!/bin/bash
#SBATCH --job-name=mag_coverage
#SBATCH --mem=32G
#SBATCH -c 1
#SBATCH --time=2:00:00
#SBATCH --error=log/bacteroides_pul/mag_coverage_%j.err
#SBATCH --output=log/bacteroides_pul/mag_coverage_%j.out
#SBATCH --partition=cpu

# Compute length-weighted average read depth for each MAG using the per-contig
# depth values from the VAMB abundance.tsv files (actual read depth, not
# SPAdes k-mer coverage).
#
# abundance.tsv path: analyses/enterococcus_diversity/binning/short/isabl1/vamb/multi/{patient}/abundance.tsv
# Column 1: contigname (matches FASTA headers), Column 2: depth
#
# Outputs: analyses/bacteroides_pul/mag_coverage.tsv  (MAG_ID <TAB> coverage)

source $(conda info --base)/etc/profile.d/conda.sh
conda activate python3

python3 - << 'PYEOF'
import re
from pathlib import Path
from collections import defaultdict

MAG_DIR   = Path("analyses/bacteroides_pul/mags")
MAG_LIST  = Path("analyses/bacteroides_pul/isabl1_nc_mags.txt")
VAMB_BASE = Path("analyses/enterococcus_diversity/binning/short/isabl1/vamb/multi")
OUT       = Path("analyses/bacteroides_pul/mag_coverage.tsv")

mags = MAG_LIST.read_text().splitlines()

# All known vamb multi directory names (for pt_with_samples lookup)
vamb_dirs = {d.name for d in VAMB_BASE.iterdir() if d.is_dir()}

def get_dir_and_sample(mag):
    """Return (vamb_dir_name, source_sample) for a MAG.
    Regular MAGs:        1007_1007B_C_1  -> dir='1007',  sample='1007B'
    pt_with_samples MAGs: pt_with_samples_185_91_91H_C_1 -> dir='pt_with_samples_185_91', sample='91H'
    """
    tokens = mag.split("_")
    if tokens[0] != "pt":
        return tokens[0], tokens[1]
    # Find the longest prefix that matches a known vamb directory
    for i in range(len(tokens), 1, -1):
        candidate = "_".join(tokens[:i])
        if candidate in vamb_dirs:
            sample = tokens[i]  # token immediately after the directory name
            return candidate, sample
    return None, None

# Group MAGs by vamb directory
by_dir = defaultdict(list)
for mag in mags:
    d, _ = get_dir_and_sample(mag)
    by_dir[d].append(mag)

print(f"{len(mags)} MAGs across {len(by_dir)} vamb directories")

results = {}

for vamb_dir, dir_mags in by_dir.items():
    if vamb_dir is None:
        print(f"WARNING: could not resolve vamb dir for MAGs: {dir_mags[:3]}...")
        for mag in dir_mags:
            results[mag] = "NA"
        continue

    abund_path = VAMB_BASE / vamb_dir / "abundance.tsv"
    if not abund_path.exists():
        print(f"WARNING: abundance.tsv not found: {abund_path}")
        for mag in dir_mags:
            results[mag] = "NA"
        continue

    # Read header to build column index: sample_name -> col index (0-based after contigname)
    with open(abund_path) as f:
        header = f.readline().rstrip("\n").split("\t")
    # header[0] = "contigname", header[1:] = "{sample}.tsv" per sample
    col_index = {h.replace(".tsv", ""): i + 1 for i, h in enumerate(header[1:])}

    # Load all contig depths for this patient into memory
    # depth[contigname] = list of depths (one per sample column)
    raw = {}
    with open(abund_path) as f:
        next(f)  # skip header
        for line in f:
            parts = line.rstrip("\n").split("\t")
            raw[parts[0]] = [float(v) for v in parts[1:]]

    # For each MAG, extract contig names and lengths from FASTA, look up depths
    for mag in dir_mags:
        _, source_sample = get_dir_and_sample(mag)
        col = col_index.get(source_sample)
        if col is None:
            print(f"WARNING: sample column '{source_sample}.tsv' not found in {abund_path}")
            print(f"  Available columns: {list(col_index.keys())}")
            # Fall back to first depth column
            col = 1
        fna = MAG_DIR / f"{mag}.fna"
        if not fna.exists():
            print(f"WARNING: FASTA not found: {fna}")
            results[mag] = "NA"
            continue

        total_len = 0
        total_depth = 0.0
        missing = 0

        with open(fna) as f:
            for line in f:
                if not line.startswith(">"):
                    continue
                header = line[1:].strip()
                m = re.search(r"length_(\d+)", header)
                if not m:
                    continue
                length = int(m.group(1))
                depths = raw.get(header)
                if depths is None or col - 1 >= len(depths):
                    missing += 1
                    continue
                d = depths[col - 1]
                total_len  += length
                total_depth += length * d

        if missing:
            print(f"  {mag}: {missing} contigs not found in abundance.tsv")

        if total_len > 0:
            results[mag] = f"{total_depth / total_len:.2f}"
        else:
            results[mag] = "NA"

# Write output in MAG list order
with open(OUT, "w") as f:
    f.write("mag_id\tcoverage\n")
    for mag in mags:
        f.write(f"{mag}\t{results.get(mag, 'NA')}\n")

n_ok  = sum(1 for v in results.values() if v != "NA")
n_na  = sum(1 for v in results.values() if v == "NA")
print(f"Done. {n_ok} OK, {n_na} NA. Written to {OUT}")
PYEOF
