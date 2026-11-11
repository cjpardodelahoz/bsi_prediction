import tempfile
import unittest
from pathlib import Path

from Bio.Seq import Seq

from audit_pgap2_inputs import audit
from prepare_selection_cohort import sha256


class AuditPgap2InputsTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        coding = "GTG" + "AAA" * 20 + "TAA"
        pieces = [coding, str(Seq(coding).reverse_complement()), "ATGTAA", "AAACCCTAA"]
        assembly = self.root / "assembly.fna"
        assembly.write_text(">contig\n" + "".join(pieces) + "\n")
        gff = self.root / "input.gff"
        start = 1
        lines = []
        for index, sequence in enumerate(pieces, 1):
            strand = "-" if index == 2 else "+"
            partial = "10" if index == 4 else "00"
            end = start + len(sequence) - 1
            lines.append(f"contig\tProdigal\tCDS\t{start}\t{end}\t.\t{strand}\t0\t"
                         f"ID=1_{index};partial={partial};")
            start = end + 1
        gff.write_text("\n".join(lines) + "\n")
        faa = self.root / "input.faa"
        sequences = ["M" + "K" * 20, "M" + "K" * 20, "M", "KP"]
        faa.write_text("".join(f">contig_{index} # ID=1_{index};"
                               f"partial={'10' if index == 4 else '00'};\n{seq}*\n"
                               for index, seq in enumerate(sequences, 1)))
        self.row = {"accession": "test_genome"}
        for label, path in (("assembly", assembly), ("gff", gff), ("faa", faa),
                            ("fna", assembly), ("complete.tsv", gff)):
            self.row[f"{label}_path"] = str(path)
            self.row[f"{label}_sha256"] = sha256(path)

    def test_native_parser_translation_and_documented_exclusions(self):
        summary, excluded, changes = audit(self.row, 0, self.root)
        self.assertEqual(summary, {"accession": "test_genome", "canonical": 4,
                                   "retained": 2, "excluded": 2, "translation_changes": 0})
        self.assertEqual({row["gene_id"] for row in excluded}, {"1_3", "1_4"})
        self.assertIn("protein_shorter_than_20_aa", {row["reason"] for row in excluded})
        self.assertEqual(changes, [])

    def test_partial_alternative_start_recoding_is_explicit(self):
        assembly = Path(self.row["assembly_path"])
        assembly.write_text(assembly.read_text().replace("GTG", "ATC", 1))
        protein = Path(self.row["faa_path"])
        protein.write_text(protein.read_text().replace(
            "ID=1_1;partial=00;\nM", "ID=1_1;partial=10;\nI", 1))
        gff = Path(self.row["gff_path"])
        gff.write_text(gff.read_text().replace("ID=1_1;partial=00;", "ID=1_1;partial=10;"))
        for label in ("assembly", "fna", "faa", "gff", "complete.tsv"):
            self.row[f"{label}_sha256"] = sha256(Path(self.row[f"{label}_path"]))
        summary, _, changes = audit(self.row, 0, self.root)
        self.assertEqual(summary["translation_changes"], 1)
        self.assertEqual(changes[0]["reason"], "partial_start_recoded_to_M")
        self.assertEqual(changes[0]["canonical_aa"], "I")

    def test_resolvable_ambiguous_codon_is_explicit(self):
        assembly = Path(self.row["assembly_path"])
        assembly.write_text(assembly.read_text().replace("GTGAAA", "GTGGGN", 1))
        protein = Path(self.row["faa_path"])
        protein.write_text(protein.read_text().replace("MKK", "MXK", 1))
        for label in ("assembly", "fna", "faa"):
            self.row[f"{label}_sha256"] = sha256(Path(self.row[f"{label}_path"]))
        summary, _, changes = audit(self.row, 0, self.root)
        self.assertEqual(summary["translation_changes"], 1)
        self.assertEqual(changes[0]["reason"], "ambiguous_codon_resolved_by_pgap2")
        self.assertEqual(changes[0]["position"], 2)
        self.assertEqual(changes[0]["codon"], "GGN")
        self.assertEqual(changes[0]["canonical_aa"], "X")
        self.assertEqual(changes[0]["pgap2_aa"], "G")

    def test_changed_input_fails(self):
        Path(self.row["faa_path"]).write_text("changed\n")
        with self.assertRaisesRegex(ValueError, "Input changed"):
            audit(self.row, 0, self.root)

    def test_reverse_strand_partial_start_recoding_is_explicit(self):
        assembly = Path(self.row["assembly_path"])
        original = str(Seq("GTG" + "AAA" * 20 + "TAA").reverse_complement())
        replacement = str(Seq("ATC" + "AAA" * 20 + "TAA").reverse_complement())
        assembly.write_text(assembly.read_text().replace(original, replacement, 1))
        protein = Path(self.row["faa_path"])
        protein.write_text(protein.read_text().replace(
            "ID=1_2;partial=00;\nM", "ID=1_2;partial=01;\nI", 1))
        gff = Path(self.row["gff_path"])
        gff.write_text(gff.read_text().replace("ID=1_2;partial=00;", "ID=1_2;partial=01;"))
        for label in ("assembly", "fna", "faa", "gff", "complete.tsv"):
            self.row[f"{label}_sha256"] = sha256(Path(self.row[f"{label}_path"]))
        summary, _, changes = audit(self.row, 0, self.root)
        self.assertEqual(summary["translation_changes"], 1)
        self.assertEqual(changes[0]["gene_id"], "1_2")

    def test_retained_protein_mismatch_fails(self):
        path = Path(self.row["faa_path"])
        path.write_text(path.read_text().replace("MKK", "MAK", 1))
        self.row["faa_sha256"] = sha256(path)
        with self.assertRaisesRegex(ValueError, "translation mismatch"):
            audit(self.row, 0, self.root)


if __name__ == "__main__":
    unittest.main()
