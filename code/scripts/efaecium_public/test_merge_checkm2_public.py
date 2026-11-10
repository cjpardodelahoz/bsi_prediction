import csv
import importlib.util
from pathlib import Path
import tempfile
import unittest


SPEC = importlib.util.spec_from_file_location(
    "merge_checkm2_public", Path(__file__).with_name("merge_checkm2_public.py")
)
assert SPEC is not None and SPEC.loader is not None
qc = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(qc)


class MergeTests(unittest.TestCase):
    def test_thresholds(self):
        self.assertEqual(qc.qc_status(90, 5), ("pass", "thresholds_met"))
        self.assertEqual(qc.qc_status(90, 10), ("pass", "thresholds_met"))
        self.assertEqual(qc.qc_status(99, 10.01), ("fail", "contamination_gt_10"))
        self.assertEqual(qc.qc_status(89, 6), ("fail", "completeness_lt_90"))
        self.assertEqual(qc.qc_status(89, 11),
                         ("fail", "completeness_lt_90;contamination_gt_10"))

    def test_manifest_lifecycle_and_invalid_report(self):
        with tempfile.TemporaryDirectory() as directory:
            project = Path(directory)
            root = project / "analyses/efaecium_public/checkm2"
            root.mkdir(parents=True)
            manifest = project / "document/tables/efaecium_public_genome_manifest.csv"
            qc.write_table(manifest, ["accession", "checkm_completeness"], [
                {"accession": "A", "checkm_completeness": "98"},
                {"accession": "B", "checkm_completeness": "NA"},
            ], ",")
            (root / "genome_list.tsv").write_text("A\t/assembly.fna\n")
            qc.merge(project, initialize=True)
            rows = qc.read_table(manifest, ",")
            self.assertEqual(rows[0]["checkm2_status"], "pending")
            self.assertEqual(rows[1]["checkm2_status"], "assembly_unavailable")
            self.assertEqual(rows[0]["assembly_fasta_path"], "/assembly.fna")
            self.assertEqual(rows[1]["assembly_fasta_path"], "NA")
            batch = root / "batches/1"
            qc.write_table(batch / "complete.tsv",
                           ["version", "database", "array_job", "task", "completed_utc"],
                           [{"version": "1.1.0", "database": "/db", "array_job": "1",
                             "task": "1", "completed_utc": "2026-11-09"}])
            report = {"Name": "A", **dict.fromkeys(qc.REPORT_FIELDS, "1")}
            report.update({"Completeness": "99", "Contamination": "0.5",
                           "GC_Content": "0.38", "Coding_Density": "0.9"})
            qc.write_table(batch / "output/quality_report.tsv", list(report), [report])
            qc.merge(project)
            rows = qc.read_table(manifest, ",")
            self.assertEqual(rows[0]["checkm2_qc_status"], "pass")
            self.assertEqual(rows[0]["checkm_completeness"], "98")
            self.assertEqual(rows[0]["assembly_fasta_path"], "/assembly.fna")
            self.assertEqual(qc.read_table(root / "qc_metrics.tsv")[0]["assembly_fasta_path"],
                             "/assembly.fna")
            self.assertEqual(len(rows), 2)
            before = manifest.read_bytes()
            report["Completeness"] = "nan"
            qc.write_table(batch / "output/quality_report.tsv", list(report), [report])
            with self.assertRaises(ValueError):
                qc.merge(project)
            self.assertEqual(manifest.read_bytes(), before)
            report["Completeness"] = "99"
            report["Name"] = "unexpected"
            qc.write_table(batch / "output/quality_report.tsv", list(report), [report])
            with self.assertRaises(ValueError):
                qc.merge(project)
            self.assertEqual(manifest.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
