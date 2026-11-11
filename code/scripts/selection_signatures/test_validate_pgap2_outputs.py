import csv
import tempfile
import unittest
from pathlib import Path

from prepare_selection_cohort import sha256
from validate_pgap2_outputs import validate


class ValidatePgap2OutputsTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.result = self.root / "result"
        self.result.mkdir()
        rows = []
        for accession in ("genome_A", "genome_B"):
            protein = self.root / f"{accession}.faa"
            protein.write_text(">contig_1 # ID=1_1;partial=00;\nMKK*\n")
            row = {"accession": accession}
            for label in ("assembly", "gff", "faa", "fna", "complete.tsv"):
                row[f"{label}_path"] = str(protein)
                row[f"{label}_sha256"] = sha256(protein)
            rows.append(row)
        with (self.root / "cohort.tsv").open("w") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        (self.root / "excluded_genes.tsv").write_text("accession\tgene_id\tpartial\treason\n")
        (self.result / "total.involved_annot.tsv").write_text(
            "#Gene_index\tStrain\n"
            "0:0:0\tgenome_A\tcontig\t[0:12](+)\t3\t1_1\t\t\tATGAAAAAATAA\tMKK\n"
            "1:0:0\tgenome_B\tcontig\t[0:12](+)\t3\t1_1\t\t\tATGAAAAAATAA\tMKK\n"
        )
        (self.result / "total.involved_prot.fa").write_text(">0:0:0\nMKK*\n>1:0:0\nMKK*\n")
        (self.result / "pgap2.partition.gene_content.csv").write_text(
            "#Clust,genome_A,genome_B\nclust_0,1_1,1_1\n"
        )
        (self.result / "pgap2.partition.gene_content.pav").write_text(
            "#Clust\tgenome_A\tgenome_B\nclust_0\t1\t1\n"
        )

    def test_exact_membership_with_repeated_local_gene_ids(self):
        validate(self.root)
        self.assertTrue((self.root / "output_validation.json").is_file())

    def test_missing_gene_fails(self):
        (self.result / "pgap2.partition.gene_content.csv").write_text(
            "#Clust,genome_A,genome_B\nclust_0,1_1,\n"
        )
        (self.result / "pgap2.partition.gene_content.pav").write_text(
            "#Clust\tgenome_A\tgenome_B\nclust_0\t1\t0\n"
        )
        with self.assertRaisesRegex(ValueError, "every audited gene"):
            validate(self.root)

    def test_copy_count_disagreement_fails(self):
        path = self.result / "pgap2.partition.gene_content.pav"
        path.write_text(path.read_text().replace("clust_0\t1\t1", "clust_0\t2\t1"))
        with self.assertRaisesRegex(ValueError, "copy counts"):
            validate(self.root)

    def test_duplicate_assignment_fails(self):
        for name, row in (("pgap2.partition.gene_content.csv", "clust_1,1_1,1_1\n"),
                          ("pgap2.partition.gene_content.pav", "clust_1\t1\t1\n")):
            path = self.result / name
            path.write_text(path.read_text() + row)
        with self.assertRaisesRegex(ValueError, "multiply assigned"):
            validate(self.root)


if __name__ == "__main__":
    unittest.main()
