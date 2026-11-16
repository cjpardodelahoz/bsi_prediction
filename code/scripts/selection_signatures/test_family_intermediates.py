import unittest

from family_intermediates import informative_columns, window_calls


class IntermediateTest(unittest.TestCase):
    def test_informative_columns_use_genome_weights(self):
        alignment = {"a": "AAAA", "b": "CCCC", "c": "ACAA"}
        counts = {"a": 90, "b": 10, "c": 1}
        families = {"a": 1, "b": 2, "c": 1}
        self.assertEqual(len(informative_columns(alignment, counts, families, (1, 2))), 4)

    def test_mixed_window_support(self):
        columns = [(0, "A", "C"), (1, "A", "C"), (2, "A", "C"),
                   (100, "A", "C"), (101, "A", "C"), (102, "A", "C")]
        sequence = "AAA" + "A" * 97 + "CCC"
        self.assertEqual(window_calls(sequence, columns), [(0, 1, 3), (1, 2, 3)])

    def test_insufficient_evidence_is_uncalled(self):
        self.assertEqual(window_calls("AC", [(0, "A", "C"), (1, "A", "C")]), [])


if __name__ == "__main__":
    unittest.main()
