import unittest

from family_indels import gap_events


class GapEventTest(unittest.TestCase):
    def test_insertions_and_deletions_are_separate(self):
        self.assertEqual(gap_events("AA--CCGG", "AATT--GG"), (2, 2, 1, 1))

    def test_separated_runs(self):
        self.assertEqual(gap_events("A--A-A", "ATTA-A"), (2, 0, 1, 0))
        self.assertEqual(gap_events("A--A-A", "ATTATA"), (3, 0, 2, 0))

    def test_mismatched_alignment_lengths_fail(self):
        with self.assertRaises(ValueError):
            gap_events("AA", "A")


if __name__ == "__main__":
    unittest.main()
