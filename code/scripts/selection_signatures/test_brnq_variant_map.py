import unittest

from brnq_variant_map import variant_rows


class BrnqVariantMapTest(unittest.TestCase):
    def test_one_based_coordinates_and_inclusive_tm_boundaries(self):
        rows = variant_rows("AAAAA", "AVVVA", [(2, 3)])
        self.assertEqual([r["position"] for r in rows], [2, 3, 4])
        self.assertEqual([r["predicted_tm"] for r in rows], [
            "TM1", "TM1", "outside_predicted_TM"
        ])
        self.assertEqual(rows[0]["substitution"], "A2V")

    def test_identical_sequences_have_no_variants(self):
        self.assertEqual(variant_rows("ACDE", "ACDE", []), [])

    def test_indels_rejected_instead_of_silently_truncated(self):
        with self.assertRaises(ValueError):
            variant_rows("ACD", "AC", [])

    def test_nonstandard_residues_rejected(self):
        with self.assertRaises(ValueError):
            variant_rows("AC-", "ACD", [])


if __name__ == "__main__":
    unittest.main()
