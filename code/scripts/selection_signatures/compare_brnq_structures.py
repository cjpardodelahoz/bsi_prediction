import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path
from urllib.request import urlopen

import Bio
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "analyses/selection_signatures/family_discovery/brnq_comparison"
USALIGN = "/Users/pardodc/miniconda3/envs/us-align/bin/USalign"
ACCESSIONS = {
    "candidate_family1": "Q3XYT8",
    "BrnQ1": "A0A0H2XHJ7",
    "BrnQ2": "A0A0H2XJ87",
    "BrnQ3": "Q2FH31",
}


def fetch(url):
    with urlopen(url, timeout=90) as response:
        return response.read()


def main():
    models = OUT / "structures"
    models.mkdir(exist_ok=True)
    sequences = {r.id: str(r.seq) for r in SeqIO.parse(OUT / "proteins.faa", "fasta")}
    metadata = {}
    for name, accession in ACCESSIONS.items():
        raw = fetch(f"https://alphafold.ebi.ac.uk/api/prediction/{accession}")
        (models / f"{name}_metadata.json").write_bytes(raw)
        entry = json.loads(raw)[0]
        expected = sequences["clust_203__family1" if name == "candidate_family1" else name]
        assert entry["sequence"] == expected, (name, "model sequence differs")
        pdb = fetch(entry["pdbUrl"])
        path = models / f"{name}.pdb"
        path.write_bytes(pdb)
        chain = PDBParser(QUIET=True).get_structure(name, path)[0]["A"]
        residues = [r for r in chain if r.id[0] == " "]
        assert "".join(seq1(r.resname) for r in residues) == expected
        confidence = [r["CA"].bfactor for r in residues]
        high = [r for r in residues if r["CA"].bfactor >= 70]
        # Preserve full atom records and original residue numbering.
        high_ids = {r.id[1] for r in high}
        filtered = [
            line for line in pdb.decode().splitlines()
            if line.startswith("ATOM  ") and int(line[22:26]) in high_ids
        ]
        (models / f"{name}_plddt70.pdb").write_text("\n".join(filtered) + "\nEND\n")
        metadata[name] = {
            "accession": accession,
            "pdb_url": entry["pdbUrl"],
            "sequence_sha256": hashlib.sha256(expected.encode()).hexdigest(),
            "pdb_sha256": hashlib.sha256(pdb).hexdigest(),
            "length": len(residues),
            "mean_plddt": sum(confidence) / len(confidence),
            "fraction_plddt70": len(high) / len(residues),
            "prediction_method": entry.get("toolUsed"),
            "model_date": entry.get("modelCreatedDate"),
        }
    results = []
    for name in ("BrnQ1", "BrnQ2", "BrnQ3"):
        for suffix in ("", "_plddt70"):
            command = [
                USALIGN, str(models / f"candidate_family1{suffix}.pdb"),
                str(models / f"{name}{suffix}.pdb"), "-mol", "prot",
            ]
            result = subprocess.run(command, check=True, capture_output=True, text=True)
            (models / f"candidate_vs_{name}{suffix}.txt").write_text(result.stdout)
            matched = re.search(
                r"Aligned length=\s*(\d+), RMSD=\s*([\d.]+),"
                r" Seq_ID=n_identical/n_aligned=\s*([\d.]+)", result.stdout,
            )
            assert matched, result.stdout
            scores = re.findall(r"TM-score=\s*([\d.]+)", result.stdout)
            assert len(scores) >= 2
            results.append({
                "target": name,
                "selection": "all_residues" if not suffix else "pLDDT_ge_70_each_model",
                "aligned_residues": int(matched[1]),
                "rmsd_angstrom": float(matched[2]),
                "structural_alignment_sequence_identity": float(matched[3]),
                "tm_score_normalized_candidate": float(scores[0]),
                "tm_score_normalized_target": float(scores[1]),
            })
    with (models / "comparison.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(results)
    (models / "provenance.json").write_text(json.dumps({
        "biopython": Bio.__version__,
        "models": metadata,
        "method": "USalign sequence-independent monomer alignment; full models and models independently filtered to CA pLDDT >=70.",
        "candidate_model_exact_family1_sequence": True,
        "family2_not_modeled": True,
    }, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
