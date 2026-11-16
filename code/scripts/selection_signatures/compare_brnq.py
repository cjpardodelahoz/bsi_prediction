import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import Bio
from Bio import SeqIO, pairwise2
from Bio.Align import substitution_matrices


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "analyses/selection_signatures/family_discovery/brnq_comparison"
REFERENCES = {
    "BrnQ1": ("A0A0H2XHJ7", "SAUSA300_0188"),
    "BrnQ2": ("A0A0H2XJ87", "SAUSA300_0306"),
    "BrnQ3": ("Q2FH31", "SAUSA300_1300"),
}


def main():
    OUT.mkdir(exist_ok=True)
    sequences = {}
    provenance = {"biopython": Bio.__version__, "references": {}}
    for name, (accession, locus) in REFERENCES.items():
        url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
        with urlopen(url, timeout=60) as response:
            raw = response.read()
        entry = json.loads(raw)
        assert any(
            locus in gene.get("orderedLocusNames", [{}])[0].get("value", "")
            for gene in entry["genes"]
        ), (accession, locus)
        (OUT / f"{name}.json").write_bytes(raw)
        sequence = entry["sequence"]["value"]
        assert len(sequence) == entry["sequence"]["length"]
        sequences[name] = sequence
        provenance["references"][name] = {
            "accession": accession,
            "locus": locus,
            "url": url,
            "length": len(sequence),
            "sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "organism": entry["organism"]["scientificName"],
        }
    source = ROOT / (
        "analyses/selection_signatures/family_discovery/"
        "reference_candidates/top_families.faa"
    )
    for record in SeqIO.parse(source, "fasta"):
        if record.id.startswith("clust_203__"):
            sequences[record.id] = str(record.seq)
    assert len(sequences) == 5
    with (OUT / "proteins.faa").open("w") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n{sequence}\n")
    matrix = substitution_matrices.load("BLOSUM62")
    names = list(sequences)
    rows = []
    with (OUT / "alignments.txt").open("w") as handle:
        for i, query in enumerate(names):
            for target in names[i + 1:]:
                a, b = sequences[query], sequences[target]
                for mode in ("global", "local"):
                    align = (
                        pairwise2.align.globalds
                        if mode == "global"
                        else pairwise2.align.localds
                    )
                    result = align(a, b, matrix, -10, -0.5, one_alignment_only=True)[0]
                    assert result.seqA.replace("-", "") == a
                    assert result.seqB.replace("-", "") == b
                    pairs = list(zip(
                        result.seqA[result.start:result.end],
                        result.seqB[result.start:result.end],
                    ))
                    both = [(x, y) for x, y in pairs if x != "-" and y != "-"]
                    identical = sum(x == y for x, y in both)
                    positive = sum(matrix[x, y] > 0 for x, y in both)
                    row = {
                        "query": query,
                        "target": target,
                        "mode": mode,
                        "query_length": len(a),
                        "target_length": len(b),
                        "score": result.score,
                        "alignment_columns": len(pairs),
                        "paired_residues": len(both),
                        "identical_residues": identical,
                        "identity_pct_alignment": 100 * identical / len(pairs),
                        "identity_pct_paired": 100 * identical / len(both),
                        "positive_pct_alignment": 100 * positive / len(pairs),
                        "query_paired_coverage_pct": 100 * len(both) / len(a),
                        "target_paired_coverage_pct": 100 * len(both) / len(b),
                    }
                    rows.append(row)
                    handle.write(
                        f"\n{query} versus {target}, {mode}\n"
                        + pairwise2.format_alignment(*result, full_sequences=True)
                    )
    with (OUT / "comparison.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    provenance["method"] = (
        "Biopython pairwise2 globalds/localds, BLOSUM62, gap open -10, "
        "gap extension -0.5; identity denominator includes gap columns; "
        "coverage is paired non-gap residues divided by protein length."
    )
    provenance["source_sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    for row in rows:
        if row["mode"] == "global":
            print(
                row["query"], row["target"],
                f"identity={row['identity_pct_alignment']:.2f}%",
                f"positive={row['positive_pct_alignment']:.2f}%",
                f"coverage={row['query_paired_coverage_pct']:.2f}/"
                f"{row['target_paired_coverage_pct']:.2f}%",
            )


if __name__ == "__main__":
    main()
