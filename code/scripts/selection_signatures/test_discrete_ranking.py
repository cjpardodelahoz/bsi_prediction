import unittest

from discrete_ranking import family_metrics


class DiscreteRankingTest(unittest.TestCase):
    def test_exact_weighted_pairs_and_lengths(self):
        alignment = {"a": "AAAA", "b": "AAAT", "c": "TTTT", "d": "TT-T"}
        calls = ([{"family": "1", "protein_sha256": "a"}] * 2
                 + [{"family": "1", "protein_sha256": "b"}]
                 + [{"family": "2", "protein_sha256": "c"}] * 2
                 + [{"family": "2", "protein_sha256": "d"}])
        m = family_metrics(calls, alignment)
        self.assertEqual(m["between_pairs"], 9)
        self.assertEqual(m["median_between_residue_differences"], 3)
        self.assertEqual((m["top_two_aa_length_min"], m["top_two_aa_length_max"]), (3, 4))
        self.assertEqual((m["comparable_length_min"], m["comparable_length_max"]), (3, 4))
        self.assertGreater(m["separation_gap"], 0)

    def test_no_overlap_raises(self):
        calls = [{"family": "1", "protein_sha256": "a"}] * 2 + [{"family": "2", "protein_sha256": "b"}] * 2
        with self.assertRaises(ValueError):
            family_metrics(calls, {"a": "AA--", "b": "--AA"})


if __name__ == "__main__":
    unittest.main()
