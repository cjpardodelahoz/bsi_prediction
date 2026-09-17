#!/usr/bin/env python3
"""
query_sra_spots.py
Reads misc_files/bacteroides_variation/all_srr_to_query.txt (unique SRR
accessions, one per line), queries NCBI E-utilities efetch in batches of 200
for runinfo (CSV format), and extracts the spot count and base count per run.

Output: misc_files/bacteroides_variation/sra_spot_counts.tsv
Columns: SRR, spots, bases

Submit as a minimal SLURM job -- no compute needed, just HTTP requests.
    sbatch --mem=2G -c 1 --time=1:00:00 --partition=cpu \
      --output=log/bacteroides_variation/query_sra_spots_%j.out \
      --error=log/bacteroides_variation/query_sra_spots_%j.err \
      --wrap="python3 code/scripts/bacteroides_variation/query_sra_spots.py"
"""

import sys
import time
import urllib.request
import urllib.error

ACCESSIONS_FILE = "misc_files/bacteroides_variation/all_srr_to_query.txt"
OUTPUT_FILE     = "misc_files/bacteroides_variation/sra_spot_counts.tsv"
BATCH_SIZE      = 200
SLEEP_BETWEEN   = 1.0   # seconds between requests (NCBI rate limit: ≤3/s without API key)
MAX_RETRIES     = 3
RETRY_SLEEP     = 10.0

EFETCH_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=sra&rettype=runinfo&retmode=csv&id={ids}"
)


def fetch_runinfo(accessions: list[str]) -> list[dict]:
    """Fetch runinfo for a batch of SRR accessions. Returns list of row dicts."""
    ids = ",".join(accessions)
    url = EFETCH_URL.format(ids=ids)
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                content = resp.read().decode("utf-8")
            # NCBI efetch runinfo CSV has no header row.
            # Fixed column positions: 0=Run, 3=spots, 4=bases
            rows = []
            for line in content.splitlines():
                line = line.strip()
                if not line:
                    continue
                cols = line.split(",")
                if len(cols) < 5:
                    continue
                run = cols[0].strip()
                spots = cols[3].strip()
                bases = cols[4].strip()
                if run.startswith("SRR") or run.startswith("ERR") or run.startswith("DRR"):
                    rows.append({"SRR": run, "spots": spots, "bases": bases})
            return rows
        except urllib.error.HTTPError as e:
            print(f"  HTTP {e.code} on attempt {attempt}: {e.reason}", flush=True)
        except Exception as e:
            print(f"  Error on attempt {attempt}: {e}", flush=True)
        if attempt < MAX_RETRIES:
            time.sleep(RETRY_SLEEP)
    print(f"  FAILED after {MAX_RETRIES} attempts for batch: {accessions[:3]}...", flush=True)
    return []


def main():
    # Optional CLI args: accessions_file [output_file [mode]]
    # mode: 'overwrite' (default) or 'append'
    accessions_file = sys.argv[1] if len(sys.argv) > 1 else ACCESSIONS_FILE
    output_file     = sys.argv[2] if len(sys.argv) > 2 else OUTPUT_FILE
    mode            = sys.argv[3] if len(sys.argv) > 3 else "overwrite"

    with open(accessions_file) as fh:
        accessions = [line.strip() for line in fh if line.strip()]
    print(f"Total SRR accessions to query: {len(accessions)}", flush=True)

    results = []
    for i in range(0, len(accessions), BATCH_SIZE):
        batch = accessions[i : i + BATCH_SIZE]
        print(
            f"Batch {i // BATCH_SIZE + 1} / {-(-len(accessions) // BATCH_SIZE)}"
            f"  ({batch[0]} .. {batch[-1]})",
            flush=True,
        )
        rows = fetch_runinfo(batch)
        results.extend(rows)
        time.sleep(SLEEP_BETWEEN)

    print(f"Total rows retrieved: {len(results)}", flush=True)

    # Report any input accessions that came back with no data
    retrieved = {r["SRR"] for r in results}
    missing = [a for a in accessions if a not in retrieved]
    if missing:
        print(f"WARNING: {len(missing)} accessions returned no data:", flush=True)
        for m in missing:
            print(f"  {m}", flush=True)

    with open(output_file, "a" if mode == "append" else "w") as fh:
        # Write header only when creating fresh
        if mode != "append":
            fh.write("SRR\tspots\tbases\n")
        for row in results:
            fh.write(f"{row['SRR']}\t{row['spots']}\t{row['bases']}\n")

    print(f"Written to {output_file} (mode={mode})", flush=True)


if __name__ == "__main__":
    main()
