import importlib.util
import sqlite3
import tempfile
import unittest
from pathlib import Path
if any(importlib.util.find_spec(m) is None for m in ("streamlit", "psutil", "streamlit_autorefresh")):
    raise unittest.SkipTest("Install webapp/requirements.txt for dashboard tests")
from streamlit.testing.v1 import AppTest
from webapp.workspace import history

APP = str(Path(__file__).resolve().parents[1]/"webapp/app.py")


class Dashboard(unittest.TestCase):
    def test_views(self):
        for view in ("storage", "portfolio", "home"):
            a = AppTest.from_file(APP, default_timeout=25)
            a.query_params["view"] = view
            a.run()
            self.assertFalse(a.exception)

    def test_history(self):
        with tempfile.TemporaryDirectory() as directory:
            db = Path(directory)/"runs.db"
            self.assertEqual(history(db), [])
            self.assertFalse(db.exists())
            con = sqlite3.connect(db)
            con.execute("CREATE TABLE runs AS SELECT 1 run_id, 'sample' project, 'today' started_at")
            con.close()
            self.assertEqual(history(db), [(1,"sample","today")])

    def test_audit(self):
        app = AppTest.from_file(APP, default_timeout=25)
        app.query_params["view"] = "table_audit"
        app.run()
        app.get("file_uploader")[0].upload("items.csv", b"item,color\na,blue\n", "text/csv").run()
        def run_button():
            return next(b for b in app.button if b.label == "Run Table Audit")
        self.assertTrue(run_button().disabled)
        app.checkbox[0].check().run()
        run_button().click().run()
        self.assertFalse(app.exception)
        self.assertEqual(len(app.get("download_button")), 2)

    def test_empty_workspace(self):
        app = AppTest.from_file(APP, default_timeout=25)
        app.run()
        self.assertTrue(any("gp-tile" in block.value and "Annotation" in block.value for block in app.markdown))
        app.button(key="start_import_project").click().run()
        self.assertFalse(app.exception)
        self.assertTrue(app.text_input(key="import_dir"))

    def test_link_preserves_original_and_conflicts(self):
        from webapp.start_page import register
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            base = root/"projects"
            first = root/"one"/"demo"
            other = root/"two"/"demo"
            for item in (first,other):
                (item/"config").mkdir(parents=True)
                (item/"config/project.yaml").write_text("project: {organism: sample}")
            link = register(base,first)
            self.assertEqual(link.resolve(),first)
            self.assertEqual(register(base,first),link)
            with self.assertRaises(FileExistsError):
                register(base,other)
            self.assertEqual(link.resolve(),first)

    def test_english_interface_on_legacy_links(self):
        for view in ("home", "open_project", "import_project", "get_genomes", "help"):
            app = AppTest.from_file(APP, default_timeout=25)
            app.query_params.update({"lang": "fa", "view": view})
            app.run()
            self.assertFalse(app.exception)
            self.assertFalse(app.get("segmented_control"))
            self.assertEqual(app.button(key="nav_home").label, "Overview")
            for item in app.button:
                self.assertNotRegex(item.label, r"[\u0600-\u06ff]")
