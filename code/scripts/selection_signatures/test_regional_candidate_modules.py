import unittest

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from regional_candidate_modules import module_partition


class CandidateModuleTest(unittest.TestCase):
    def test_average_recovers_broader_module(self):
        matrix = np.array([[1, .95, .65], [.95, 1, .9], [.65, .9, 1]])
        self.assertEqual(module_partition(matrix, .7, "average"), [[0, 1, 2]])
        self.assertEqual(module_partition(matrix, .7, "complete"), [[0, 1], [2]])

    def test_unknown_pair_is_unresolved_barrier(self):
        matrix = np.array([[1, .95, np.nan], [.95, 1, .9], [np.nan, .9, 1]])
        self.assertEqual(module_partition(matrix, .6, "average"), [[0, 1], [2]])

    def test_agrees_with_scipy_for_defined_matrices(self):
        rng = np.random.default_rng(42)
        for method in ("average", "complete"):
            matrix = rng.random((15, 15))
            matrix = (matrix+matrix.T)/2
            np.fill_diagonal(matrix, 1)
            tree = linkage(squareform(1-matrix), method=method)
            for cut in (.6, .7, .8, .9):
                expected = fcluster(tree, 1-cut, criterion="distance")
                actual = np.zeros(15, dtype=int)
                for label, members in enumerate(module_partition(matrix, cut, method)):
                    actual[members] = label
                np.testing.assert_array_equal(actual[:, None] == actual[None, :],
                                              expected[:, None] == expected[None, :])

    def test_noncontiguous_candidates_can_merge(self):
        matrix = np.array([[1, .01, .99], [.01, 1, .01], [.99, .01, 1]])
        self.assertEqual(module_partition(matrix, .8, "average"), [[0, 2], [1]])


if __name__ == "__main__":
    unittest.main()
