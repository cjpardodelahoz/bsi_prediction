import unittest

from discrete_st_sensitivity import compute


class STSensitivityTest(unittest.TestCase):
    def test_fixed_families_and_unknown_sts(self):
        calls = [
            {"st": "1", "family": "1", "protein_sha256": "a"},
            {"st": "2", "family": "1", "protein_sha256": "a"},
            {"st": "3", "family": "2", "protein_sha256": "b"},
            {"st": "4", "family": "2", "protein_sha256": "b"},
            {"st": "NA", "family": "3", "protein_sha256": "c"},
        ]
        result = compute(calls, {"a": "AAAA", "b": "TTTT", "c": "CCCC"}, "test")
        self.assertEqual(result["st_count"], 4)
        self.assertEqual(result["valid_draws"], 100)
        self.assertEqual(result["st_gap_median"], 1)
        self.assertEqual(result["st_gap_positive_fraction"], 1)

    def test_insufficient_replicates_are_missing_not_zero(self):
        calls = [{"st": "1", "family": "1", "protein_sha256": "a"},
                 {"st": "2", "family": "2", "protein_sha256": "b"}]
        result = compute(calls, {"a": "AAAA", "b": "TTTT"}, "test")
        self.assertEqual(result["valid_draws"], 0)
        self.assertIsNone(result["st_gap_median"])


if __name__ == "__main__":
    unittest.main()
