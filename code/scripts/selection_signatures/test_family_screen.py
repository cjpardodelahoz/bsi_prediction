import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

import numpy as np

from family_screen import adjusted_rand, analyze, classify, nt_diversity, protein_distances


class FamilyScreenTest(unittest.TestCase):
    def test_distance_masks_gaps_and_reports_coverage(self):
        distances, overlaps, overlap = protein_distances(["AA--AA", "AATTA-"])
        self.assertAlmostEqual(distances[0, 1], 0)
        self.assertAlmostEqual(overlap, 3 / 5)
        self.assertAlmostEqual(overlaps[1, 0], 3 / 5)

    def test_no_shared_residues_is_not_zero_distance(self):
        distances, overlaps, minimum = protein_distances(["AA--", "--AA"])
        self.assertTrue(np.isnan(distances[0, 1]))
        self.assertEqual(overlaps[0, 1], 0)
        self.assertEqual(minimum, 0)

    def test_stable_two_groups_and_copy_weighting(self):
        digests = ["a", "b", "c"]
        distances = np.array([[0, .001, .03], [.001, 0, .03], [.03, .03, 0]])
        calls = [dict(accession=str(i), digest="a" if i < 30 else "b" if i < 40 else "c",
                      st=str(i % 5)) for i in range(60)]
        assignments, families, stability = classify(distances, digests, calls, "test")
        row = next(r for r in stability if r["method"] == "complete" and r["threshold"] == .01)
        self.assertEqual(row["major_families"], 2)
        self.assertAlmostEqual(row["f2"], 20 / 60)
        self.assertAlmostEqual(row["major_between_mean"], .03)
        self.assertEqual(row["st_count"], 5)
        self.assertEqual(len(assignments), 60 * 12)
        self.assertTrue(families)

    def test_fourfold_excludes_mixed_codon_families(self):
        aligned = {"a": "MA", "b": "MA", "c": "MT"}
        proteins = {"a": "MA", "b": "MA", "c": "MT"}
        calls = [
            dict(accession="a", gene="1", digest="a", cds="ATGGCTTAA", cds_status="valid"),
            dict(accession="b", gene="1", digest="b", cds="ATGGCCTAA", cds_status="valid"),
            dict(accession="c", gene="1", digest="c", cds="ATGACTTAA", cds_status="valid"),
        ]
        result = nt_diversity(aligned, calls, proteins)
        self.assertEqual(result["cds_valid"], 3)
        self.assertEqual(result["pi4_sites"], 0)
        self.assertIsNone(result["pi4"])

    def test_fourfold_nucleotide_diversity(self):
        aligned = {"a": "MA", "b": "MA"}
        proteins = {"a": "MA", "b": "MA"}
        calls = [
            dict(accession="a", gene="1", digest="a", cds="ATGGCTTAA", cds_status="valid"),
            dict(accession="b", gene="1", digest="b", cds="ATGGCCTAA", cds_status="valid"),
        ]
        result = nt_diversity(aligned, calls, proteins)
        self.assertEqual(result["pi4_sites"], 1)
        self.assertEqual(result["pi4"], 1)
        self.assertAlmostEqual(result["nt_pi"], 1/6)

    def test_ari(self):
        self.assertAlmostEqual(adjusted_rand([1, 1, 2, 2], [2, 2, 1, 1]), 1)
        self.assertLess(adjusted_rand([1, 1, 2, 2], [1, 2, 1, 2]), 1)

    def test_end_to_end_with_mafft(self):
        db = sqlite3.connect(":memory:")
        db.row_factory = sqlite3.Row
        db.executescript("""
            CREATE TABLE proteins (grp TEXT, digest TEXT, sequence TEXT);
            CREATE TABLE calls (accession TEXT, gene TEXT, grp TEXT, st TEXT, digest TEXT,
                                cds TEXT, cds_status TEXT);
        """)
        db.executemany("INSERT INTO proteins VALUES (?,?,?)",
                       [("test", "a", "MAAAAAAAAA"), ("test", "b", "MTAAAAAAAA")])
        for i in range(610):
            digest = "a" if i < 305 else "b"
            cds = "ATG" + ("GCT" * 9 if digest == "a" else "ACT" + "GCT" * 8) + "TAA"
            db.execute("INSERT INTO calls VALUES (?,?,?,?,?,?,?)",
                       (str(i), "1", "test", str(i % 5), digest, cds, "valid"))
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "test"
            analyze("test", db, output)
            metrics = json.loads((output / "metrics.json").read_text())
            self.assertEqual(metrics["clustering_status"], "ok")
            self.assertEqual(metrics["callable"], 610)
            self.assertEqual(metrics["cds_valid"], 610)
            self.assertTrue((output / "complete.tsv").is_file())
            self.assertEqual(len((output / "assignments.tsv").read_text().splitlines()) - 1, 610 * 12)
        db.close()


if __name__ == "__main__":
    unittest.main()
