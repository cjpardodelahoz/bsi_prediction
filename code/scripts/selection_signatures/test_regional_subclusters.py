import unittest

import numpy as np

from regional_subclusters import CUTS, partition


class SubclusterTest(unittest.TestCase):
    def test_chain_does_not_merge(self):
        matrix = np.array([[1, .95, .3], [.95, 1, .9], [.3, .9, 1]])
        for method in ("unconstrained", "contiguous"):
            self.assertEqual(partition(matrix, .8, method), [[0, 1], [2]])

    def test_nonlocal_and_unknown(self):
        matrix = np.array([[1, np.nan, .95], [np.nan, 1, .2], [.95, .2, 1]])
        self.assertEqual(partition(matrix, .8, "unconstrained"), [[0, 2], [1]])
        self.assertEqual(partition(matrix, .8, "contiguous"), [[0], [1], [2]])

    def test_threshold_equality_and_negative(self):
        matrix = np.array([[1, .8, -.1], [.8, 1, .7], [-.1, .7, 1]])
        for method in ("unconstrained", "contiguous"):
            self.assertEqual(partition(matrix, .8, method), [[0, 1], [2]])
            self.assertEqual(partition(matrix, .9, method), [[0], [1], [2]])

    def test_complete_linkage_invariant_and_nested(self):
        rng = np.random.default_rng(42)
        matrix = rng.random((20, 20))
        matrix = (matrix+matrix.T)/2
        np.fill_diagonal(matrix, 1)
        for method in ("unconstrained", "contiguous"):
            previous = [list(range(20))]
            for cut in CUTS:
                groups = partition(matrix, cut, method)
                self.assertEqual(sorted(i for g in groups for i in g), list(range(20)))
                for members in groups:
                    self.assertTrue(any(set(members) <= set(g) for g in previous))
                    self.assertGreaterEqual(matrix[np.ix_(members, members)].min(), cut-1e-12)
                    if method == "contiguous":
                        self.assertEqual(members, list(range(min(members), max(members)+1)))
                previous = groups

    def test_unknown_prevents_larger_supported_group(self):
        matrix = np.array([[1, .99, np.nan], [.99, 1, .98], [np.nan, .98, 1]])
        for method in ("unconstrained", "contiguous"):
            self.assertEqual(partition(matrix, .6, method), [[0, 1], [2]])


if __name__ == "__main__":
    unittest.main()
