import unittest
import tempfile
from pathlib import Path

from reference_candidates_report import adjust_bh, best_mappings
from top_family_annotations import read_annotations


class ReferenceMappingTest(unittest.TestCase):
    def test_reciprocal_best_and_ambiguity(self):
        mappings = best_mappings({
            ("a", "ref1"): {"bitscore": 100},
            ("b", "ref1"): {"bitscore": 90},
            ("c", "ref2"): {"bitscore": 80},
            ("c", "ref3"): {"bitscore": 80},
        })
        self.assertEqual(mappings["a"]["mapping_status"], "reciprocal_best")
        self.assertEqual(mappings["b"]["mapping_status"], "nonreciprocal_or_merged")
        self.assertEqual(mappings["c"]["mapping_status"], "ambiguous_target_tie")

    def test_bh(self):
        values = adjust_bh([.01, .04, .03, 1])
        for observed, expected in zip(values, [.04, .0533333333333, .0533333333333, 1]):
            self.assertAlmostEqual(observed, expected)
        self.assertEqual(adjust_bh([.01, .01]), [.01, .01])

    def test_eggnog_header_and_duplicates(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "annotations.tsv"
            path.write_text("## emapper\n#query\tPreferred_name\nq1\tmutS\n## done\n")
            self.assertEqual(read_annotations(path)["q1"]["Preferred_name"], "mutS")
            with path.open("a") as handle:
                handle.write("q1\tmutS\n")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                read_annotations(path)


if __name__ == "__main__":
    unittest.main()
