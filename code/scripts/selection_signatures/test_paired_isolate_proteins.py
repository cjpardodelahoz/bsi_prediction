import unittest

from paired_isolate_proteins import alignment_metrics, unique_best


class PairedProteinsTest(unittest.TestCase):
    def test_exact_shared_alleles(self):
        r, sites, _ = alignment_metrics(["ACDE", "AFDE", "ACDE", "AFDE"])
        self.assertEqual(r["exact_phenotype_alleles"], 1)
        self.assertEqual(sites, [(2, 2, "C", "F")])

    def test_private_changes_not_shared(self):
        r, sites, _ = alignment_metrics(["ACDE", "AFDE", "ACDK", "AFDR"])
        self.assertEqual(r["exact_phenotype_alleles"], 0)
        self.assertEqual(len(sites), 1)
        self.assertEqual(r["both_patient_pairs_differ"], 1)

    def test_patient_not_phenotype_partition(self):
        r, sites, _ = alignment_metrics(["AC", "AC", "AF", "AF"])
        self.assertEqual(sites, [])
        self.assertEqual(r["both_patient_pairs_differ"], 0)

    def test_gaps_and_unknowns_not_substitutions(self):
        r, sites, gaps = alignment_metrics(["A-CDX", "AFCDK", "A-CDX", "AFCDK"])
        self.assertEqual(sites, [])
        self.assertEqual(len(gaps), 1)
        self.assertEqual(r["all_four_comparable"], 3)

    def test_tied_best_is_not_resolved(self):
        self.assertIsNone(unique_best({"a": 20, "b": 20}))
        self.assertEqual(unique_best({"a": 21, "b": 20}), "a")


if __name__ == "__main__":
    unittest.main()
