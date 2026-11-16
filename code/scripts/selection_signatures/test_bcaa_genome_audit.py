import tempfile
import unittest
from pathlib import Path

from bcaa_genome_audit import parse_hits, write_rows


class BcaaGenomeAuditTest(unittest.TestCase):
    def parse(self, identity=30, start=1, end=90, evalue="1e-20"):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hits.tsv"
            path.write_text(
                f"ref\ttarget\t{identity}\t100\t100\t400\t{start}\t{end}\t"
                f"500\t201\t{evalue}\t80\n"
            )
            return parse_hits(path)[0]

    def test_coordinate_coverage_not_gapped_alignment_length(self):
        row = self.parse(end=60)
        self.assertEqual(row["query_coverage"], .6)
        self.assertFalse(row["supported_full_length_homology"])

    def test_reverse_genome_coordinates_do_not_change_query_coverage(self):
        row = self.parse()
        self.assertEqual(row["query_coverage"], .9)
        self.assertTrue(row["supported_full_length_homology"])

    def test_identity_and_significance_thresholds(self):
        self.assertFalse(self.parse(identity=24.9)["supported_full_length_homology"])
        self.assertFalse(self.parse(evalue="1e-8")["supported_full_length_homology"])
        self.assertTrue(self.parse(identity=25, end=70, evalue="1e-10")["supported_full_length_homology"])

    def test_empty_search_is_retained_as_empty_not_an_error(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hits.tsv"
            path.write_text("")
            self.assertEqual(parse_hits(path), [])

    def test_empty_report_fails_explicitly(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):
                write_rows(Path(directory) / "report.tsv", [])


if __name__ == "__main__":
    unittest.main()
