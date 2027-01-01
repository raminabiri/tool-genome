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
