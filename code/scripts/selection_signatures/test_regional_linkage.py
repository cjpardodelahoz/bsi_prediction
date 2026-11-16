import unittest

import numpy as np

from family_screen import adjusted_rand
from regional_linkage import partition_metrics, within_st


class RegionalLinkageTest(unittest.TestCase):
    def test_label_invariance_and_missing(self):
        result = partition_metrics(np.array([1, 1, 2, 2, 0]), np.array([2, 2, 1, 1, 1]))
        self.assertEqual(result["n"][0], 4)
        self.assertEqual(result["ari"][0], 1)
        self.assertEqual(result["r2"][0], 1)
        np.testing.assert_array_equal(result["cells"][0], [0, 2, 2, 0])

    def test_binary_exclusions_and_constants(self):
        result = partition_metrics(np.array([[1, 1, 2, 2, 3], [1, 1, 1, 0, 0]]),
                                   np.array([[1, 2, 1, 2, 3], [2, 2, 2, 2, 0]]))
        self.assertEqual(result["binary_n"][0], 4)
        self.assertEqual(result["r2"][0], 0)
        self.assertTrue(np.isnan(result["r2"][1]))
        self.assertTrue(np.isnan(result["ari"][1]))

    def test_vectorized_ari_against_existing_helper(self):
        rng = np.random.default_rng(42)
        x, y = rng.integers(0, 5, size=(100, 40)), rng.integers(0, 4, size=(100, 40))
        observed = partition_metrics(x, y)
        for i in range(len(x)):
            mask = (x[i] > 0) & (y[i] > 0)
            self.assertAlmostEqual(observed["ari"][i], adjusted_rand(x[i, mask], y[i, mask]))

    def test_lineage_fixed_is_uninformative(self):
        x = np.array([1]*20+[2]*20)
        sts = np.array(["A"]*20+["B"]*20)
        result, _ = within_st(x, x, sts, np.random.default_rng(1))
        self.assertEqual(result["both_variable_sts"], 0)
        self.assertIsNone(result["within_st_r2"])
        self.assertIsNone(result["within_st_permutation_p"])

    def test_within_st_linkage_and_decoupling(self):
        x = np.array([1]*10+[2]*10+[1]*10+[2]*10)
        sts = np.array(["A"]*20+["B"]*20)
        linked, _ = within_st(x, x, sts, np.random.default_rng(1))
        independent, _ = within_st(x, np.array([1, 2]*20), sts, np.random.default_rng(1))
        self.assertEqual(linked["both_variable_sts"], 2)
        self.assertEqual(linked["within_st_r2"], 1)
        self.assertLessEqual(linked["within_st_permutation_p"], .002)
        self.assertEqual(independent["within_st_r2"], 0)
        self.assertEqual(independent["within_st_permutation_p"], 1)

    def test_unknown_st_omitted(self):
        result, _ = within_st(np.array([1, 2]), np.array([1, 2]), np.array(["NA", "NA"]),
                              np.random.default_rng(1))
        self.assertEqual(result["known_st_binary_n"], 0)

    def test_permutation_matches_small_exact_null(self):
        x = np.array([1, 1, 2, 2])
        result, _ = within_st(x, x, np.array(["A"]*4), np.random.default_rng(42), permutations=9999)
        # Two of the six equally likely fixed-margin tables' label assignments
        # are at least as extreme as perfect association (either orientation).
        self.assertAlmostEqual(result["within_st_permutation_p"], 1/3, delta=.025)


if __name__ == "__main__":
    unittest.main()
