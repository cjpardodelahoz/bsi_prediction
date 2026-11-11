import csv
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from pgap2_grid import partition_agreement, prepare
from pbp1b_neighborhood import RUN_ID, oriented_neighbors, run
from prepare_selection_cohort import sha256


class GridTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which("Rscript"), "Rscript is not installed")
    def test_graphical_report_renders_all_configurations(self):
        with tempfile.TemporaryDirectory() as temporary:
            project = Path(temporary)
            report = project / "analyses/selection_signatures/pgap2_grid/report"
            report.mkdir(parents=True)
            rows, cross = [], []
            for sensitivity in ("strict", "moderate", "soft"):
                for identity in (0.98, 0.95, 0.90):
                    for confidence in (1.0, 0.99, 0.95):
                        run_id = f"{sensitivity}_{identity}_{confidence}"
                        rows.append(dict(
                            run_id=run_id, sensitivity=sensitivity, orth_id=identity,
                            hconf_thre=confidence, groups=22704, single_copy_core_99=1252,
                            duplicated_groups=2263, pbp1b_groups_high_confidence=2,
                            pbp1b_largest_group_fraction=0.73, pbp1b_noncontrol_members=0,
                            pbp1b_groups_overlapping_related_pbp_controls=0,
                            baseline_pairs_retained=1.0, run_pairs_in_baseline=0.98,
                        ))
                        for group, label, count in (("clust_0", "fast_type", 468),
                                                    ("clust_1", "slow_type", 169),
                                                    ("clust_1", "intermediate", 1)):
                            cross.append(dict(run_id=run_id, group=group,
                                              classification=label, genomes=count))
            for name, records in (("metrics.tsv", rows), ("pbp1b_cross.tsv", cross)):
                with (report / name).open("w") as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t")
                    writer.writeheader()
                    writer.writerows(records)
            subprocess.run(
                ["Rscript", str(Path(__file__).with_name("plot_pgap2_grid.R")), str(project)],
                check=True, capture_output=True, text=True,
            )
            plots = list(report.glob("*.png"))
            self.assertEqual(len(plots), 4)
            for plot in plots:
                self.assertEqual(plot.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")
                self.assertGreater(plot.stat().st_size, 1000)
            self.assertTrue((report / "report.md").is_file())

    def test_identical_split_and_merged_partitions(self):
        baseline = {1: "A", 2: "A", 3: "B", 4: "B"}
        self.assertEqual(partition_agreement(baseline, baseline),
                         {"baseline_pairs_retained": 1.0, "run_pairs_in_baseline": 1.0})
        split = partition_agreement(baseline, {1: "a", 2: "b", 3: "c", 4: "c"})
        self.assertEqual(split["baseline_pairs_retained"], 0.5)
        self.assertEqual(split["run_pairs_in_baseline"], 1.0)
        merged = partition_agreement(baseline, dict.fromkeys(baseline, "all"))
        self.assertEqual(merged["baseline_pairs_retained"], 1.0)
        self.assertAlmostEqual(merged["run_pairs_in_baseline"], 1 / 3)
        with self.assertRaises(ValueError):
            partition_agreement(baseline, {1: "A"})

    def test_full_grid_and_baseline_reuse(self):
        with tempfile.TemporaryDirectory() as temporary:
            project = Path(temporary)
            base = project / "analyses/selection_signatures/pgap2_default"
            (base / "environment").mkdir(parents=True)
            (base / "pbp1b_check").mkdir()
            (base / "complete.tsv").write_text("complete\n")
            (base / "cohort.tsv").write_text("cohort\n")
            (base / "pbp1b_check/best_hits.tsv").write_text("hits\n")
            (base / "environment/pgap2_version.txt").write_text("2.4.3\n")
            prepare(project)
            root = base.parent / "pgap2_grid"
            with (root / "configurations.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 27)
            self.assertEqual(len({row["run_id"] for row in rows}), 27)
            self.assertEqual(sum(int(row["reused_baseline"]) for row in rows), 1)
            self.assertEqual(rows[0]["sensitivity"], "strict")
            self.assertEqual(rows[0]["orth_id"], "0.98")
            self.assertEqual(rows[0]["hconf_thre"], "1.00")
            self.assertTrue((root / "runs" / rows[0]["run_id"] / "result").is_symlink())
            with self.assertRaises(FileExistsError):
                prepare(project)


class NeighborhoodTests(unittest.TestCase):
    def test_selected_partition_drives_flanks_and_centers(self):
        with tempfile.TemporaryDirectory() as temporary:
            project = Path(temporary)
            root = project / "analyses/selection_signatures"
            base = root / "pgap2_default"
            (base / "pbp1b_check").mkdir(parents=True)
            grid = root / "pgap2_grid"
            selected = grid / "runs" / RUN_ID
            (selected / "result").mkdir(parents=True)

            def table(path, rows):
                with path.open("w", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
                    writer.writeheader()
                    writer.writerows(rows)

            gff = project / "a.gff"
            gff.write_text("c\tProdigal\tCDS\t1\t3\t.\t+\t0\tID=left\n"
                           "c\tProdigal\tCDS\t4\t6\t.\t+\t0\tID=pbp\n"
                           "c\tProdigal\tCDS\t7\t9\t.\t+\t0\tID=extra\n")
            table(base / "cohort.tsv", [dict(accession="a", gff_path=str(gff),
                                              gff_sha256=sha256(gff))])
            table(base / "pbp1b_check/best_hits.tsv",
                  [dict(accession="a", gene_id="pbp", classification="fast_type")])
            table(base / "pbp1b_check/all_hmm_hits.tsv",
                  [dict(accession="a", gene_id="pbp", group="old_fast"),
                   dict(accession="a", gene_id="extra", group="old_other")])
            table(grid / "configurations.tsv",
                  [dict(run_id=RUN_ID, sensitivity="moderate", orth_id="0.95", hconf_thre="1.00")])
            (grid / "provenance.json").write_text(json.dumps({
                "cohort_sha256": sha256(base / "cohort.tsv"),
                "pbp1b_hits_sha256": sha256(base / "pbp1b_check/best_hits.tsv"),
                "configurations_sha256": sha256(grid / "configurations.tsv"),
            }))
            (selected / "complete.tsv").write_text("complete\n")
            (selected / "output_validation.json").write_text(json.dumps({
                "cohort_sha256": sha256(base / "cohort.tsv"),
            }))
            (selected / "result/pgap2.partition.gene_content.csv").write_text(
                "group,a\nnew_pbp,pbp;extra\nnew_flank,left\n")
            run(project)
            output = root / "pbp1b_neighborhood"
            summary = json.loads((output / "summary.json").read_text())
            self.assertEqual(summary["pgap2_run_id"], RUN_ID)
            self.assertEqual(summary["pbp1b_group"], "new_pbp")
            self.assertEqual(summary["total_loci"], 2)
            self.assertEqual(summary["extra_copies"], 1)
            with (output / "signatures.tsv").open() as handle:
                signatures = list(csv.DictReader(handle, delimiter="\t"))
            self.assertTrue(all(row["center_group"] == "new_pbp" for row in signatures))
            self.assertIn("new_flank:+", signatures[0]["pattern"])
            with self.assertRaises(FileExistsError):
                run(project)

    def test_reverse_orientation_matches_forward_context(self):
        forward = [{"gene_id": "left", "strand": "-"},
                   {"gene_id": "pbp", "strand": "+"},
                   {"gene_id": "right", "strand": "+"}]
        reverse = [{"gene_id": "right", "strand": "-"},
                   {"gene_id": "pbp", "strand": "-"},
                   {"gene_id": "left", "strand": "+"}]
        signature = lambda genes: [(offset, gene["gene_id"], strand)
                                   for offset, gene, strand in oriented_neighbors(genes, 1, 1)]
        self.assertEqual(signature(forward), signature(reverse))

    def test_contig_edges_are_not_wrapped(self):
        genes = [{"gene_id": "pbp", "strand": "+"}, {"gene_id": "next", "strand": "-"}]
        result = oriented_neighbors(genes, 0, 1)
        self.assertIsNone(result[0][1])
        self.assertEqual(result[-1][1]["gene_id"], "next")
        self.assertEqual(result[-1][2], "-")


if __name__ == "__main__":
    unittest.main()
