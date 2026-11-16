import csv
import tempfile
import unittest
from pathlib import Path

from audit_family_loci import eligibility, membership_rows, protein_call


class LocusAuditTest(unittest.TestCase):
    def test_pbp1b_style_multicopy_is_allowed(self):
        cells = [["gene"] for _ in range(637)] + [["gene1", "gene2"]]
        self.assertEqual(eligibility(cells), (638, 637, 1, []))

    def test_integer_thresholds_and_multicopy(self):
        cells = [["gene"] for _ in range(631)] + [[] for _ in range(7)]
        self.assertIn("presence_below_99_percent", eligibility(cells)[3])
        cells = [["gene"] for _ in range(631)] + [["a", "b"] for _ in range(7)]
        self.assertIn("multicopy_above_1_percent", eligibility(cells)[3])

    def test_protein_quality(self):
        self.assertEqual(protein_call("MAA*", "00"), ("callable", "MAA"))
        self.assertEqual(protein_call("MAX*", "00")[0], "ambiguous_residues")
        self.assertEqual(protein_call("MA*A*", "00")[0], "internal_stop")
        self.assertEqual(protein_call("MAA", "10")[0], "partial")

    def test_membership_header_and_duplicate_gene(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "membership.csv"
            with path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["#Clust", "a", "b"])
                writer.writerow(["c", "one", "two;two"])
            with self.assertRaises(ValueError):
                list(membership_rows(path, ["a", "b"]))
            with self.assertRaises(ValueError):
                list(membership_rows(path, ["b", "a"]))


if __name__ == "__main__":
    unittest.main()
