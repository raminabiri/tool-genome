import io
import json
from pathlib import Path
import tempfile
import unittest
import zipfile
from maintenance.project_review import inventory, html_report, package, table_files, extension
from maintenance.usage import measure, report_last


class Review(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name)/"demo"
        self.out=self.folder/"output"
        for d in ["qc","manuscript","integration","annotation"]:
            (self.out/d).mkdir(parents=True,exist_ok=True)
        (self.out/"integration/integrated_genome_data.tsv").write_text("genome_id\na\nb\n")
        (self.folder/"non_redundant_genome_ids.txt").write_text("a\nb\nc\n")
        (self.out/"qc/qc_report.tsv").write_text("status\nPASS\nPASS\nFAIL\n")
        (self.out/"manuscript/manuscript.md").write_text("draft")
        (self.out/"annotation/annotation_summary.tsv").write_text("genome_id\n")

    def test_report_last(self):
        self.assertEqual(report_last([19,18,1]),[1,19,18])
        self.assertEqual(report_last([2,1]),[1,2])

    def test_coverage_and_package(self):
        report=inventory(self.folder,4)
        self.assertEqual(report["Coverage"]["QC fail"],1)
        self.assertEqual(report["Coverage"]["Input minus IDs"],1)
        self.assertEqual(report["Stages"][0]["File"],"Header only")
        self.assertEqual(report["ML summaries"],0)
        for include in (False,True):
            with zipfile.ZipFile(io.BytesIO(package(report,self.folder,include))) as archive:
                self.assertIsNone(archive.testzip())
                self.assertEqual("manuscript.md" in archive.namelist(),include)
                self.assertNotIn("qc_report.tsv",archive.namelist())

    def test_link_and_plugin(self):
        link = self.folder.parent/"linked"
        link.symlink_to(self.folder)
        name="output/qc/qc_report.tsv"
        self.assertIn(name, list(table_files(link)))
        spec=extension({"name":"<script>", "table":name})
        report=inventory(link,4,[],[spec])
        self.assertEqual(report["Report extensions"][0]["Rows"],3)
        self.assertNotIn("<script>",html_report(report))
        self.assertNotIn("Coverage",report)
        with self.assertRaises(ValueError):
            extension({"name":"outside", "table":"../wrong.tsv"})

    def test_missing(self):
        report=inventory(self.folder.parent/"empty",0)
        self.assertIsNone(report["Coverage"]["QC pass"])
        self.assertTrue(all(r["File"]=="Missing" for r in report["Stages"]))

    def test_usage(self):
        with measure(self.folder,"sample"):
            pass
        with self.assertRaises(ValueError):
            with measure(self.folder,"sample"):
                raise ValueError("expected")
        rows=inventory(self.folder,4)["Stage usage"]
        self.assertEqual([r["Status"] for r in rows],["Returned","Interrupted or failed"])
