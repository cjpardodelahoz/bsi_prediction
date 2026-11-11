import csv
import tempfile
import unittest
from pathlib import Path

from prepare_selection_cohort import prepare, sha256


class PrepareSelectionCohortTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.project = Path(self.temporary.name)
        self.manifest = self.project / "document/tables/efaecium_public_genome_manifest.csv"
        self.manifest.parent.mkdir(parents=True)
        self.accession = "GCF_000001.1"
        assembly = self.project / "assembly.fna"
        assembly.write_text(">contig\nATGTAA\n")
        self.row = dict(
            accession=self.accession, species="Enterococcus faecium",
            assembly_status="complete", checkm2_qc_status="pass",
            checkm2_completeness="99", checkm2_contamination="10",
            assembly_fasta_path=str(assembly),
        )
        self.prodigal = self.project / "analyses/efaecium_public/prodigal"
        self.prodigal.mkdir(parents=True)
        for extension in ("gff", "faa", "fna"):
            (self.prodigal / f"{self.accession}.{extension}").write_text("test\n")
        (self.prodigal / f"{self.accession}.complete.tsv").write_text(
            "accession\tassembly\ttranslation_table\n"
            f"{self.accession}\t{assembly}\t11\n"
        )
        self.root = self.project / "analyses/selection_signatures/pgap2_default"

    def write_manifest(self, rows):
        with self.manifest.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(self.row))
            writer.writeheader()
            writer.writerows(rows)

    def test_freezes_only_eligible_genomes_and_original_inputs(self):
        rows = [self.row]
        for index, (field, value) in enumerate((
            ("species", "Enterococcus faecalis"),
            ("assembly_status", "draft"),
            ("checkm2_qc_status", "fail"),
            ("checkm2_qc_status", "unknown"),
        )):
            rows.append(dict(self.row, **{field: value, "accession": f"excluded_{index}"}))
        self.write_manifest(rows)
        prepare(self.project)
        with (self.root / "cohort.tsv").open() as handle:
            cohort = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([row["accession"] for row in cohort], [self.accession])
        self.assertEqual(sha256(self.root / "manifest_snapshot.csv"), sha256(self.manifest))
        self.assertEqual(
            (self.root / f"input/{self.accession}.fna").resolve(),
            Path(self.row["assembly_fasta_path"]).resolve(),
        )
        with self.assertRaises(FileExistsError):
            prepare(self.project)

    def test_rejects_duplicate_accessions_before_publishing(self):
        self.write_manifest([self.row, self.row])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            prepare(self.project)
        self.assertFalse((self.root / "cohort.tsv").exists())

    def test_rejects_inconsistent_qc(self):
        self.write_manifest([dict(self.row, checkm2_contamination="10.01")])
        with self.assertRaisesRegex(ValueError, "QC status"):
            prepare(self.project)

    def test_requires_all_canonical_outputs(self):
        self.write_manifest([self.row])
        (self.prodigal / f"{self.accession}.faa").unlink()
        with self.assertRaisesRegex(ValueError, "input required"):
            prepare(self.project)


if __name__ == "__main__":
    unittest.main()
