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
        for view in ("storage", "portfolio", "home", "review", "plugins"):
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
        self.assertIn("Annotation", app.button(key="tool_1").label)
        app.button(key="tool_1").click().run()
        self.assertIn("✓", app.button(key="tool_1").label)
        app.button(key="tool_1").click().run()
        self.assertNotIn("✓", app.button(key="tool_1").label)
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

    def test_manual_folders(self):
        from webapp.project_setup import create_config, pending, CONFIG
        from modules.core.config import build_context
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            folder = base/"Manual"
            data = folder/"input"/"genomes"
            data.mkdir(parents=True)
            (data/"item.FNA").write_text("placeholder")
            self.assertEqual(pending(base), [folder])
            root = create_config(base,folder,"Manual","sample")
            self.assertEqual(build_context(root/CONFIG).input_root,data)
            self.assertFalse(pending(base))
            before = (root/CONFIG).read_bytes()
            with self.assertRaises(ValueError):
                create_config(base,folder,"Alternate","other")
            self.assertEqual(before,(root/CONFIG).read_bytes())

    def test_flat_input_and_settings(self):
        from webapp.project_setup import create_config, CONFIG
        from webapp.tool_picker import save_choices, read_choices
        from modules.core.config import build_context
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            folder = base/"manual"
            folder.mkdir()
            with self.assertRaises(ValueError):
                create_config(base,folder,"manual","sample")
            (folder/"item.fa").write_text("placeholder")
            root = create_config(base,folder,"manual","sample")
            ctx = build_context(root/CONFIG)
            self.assertEqual(ctx.input_root,folder)
            self.assertNotIn(folder,ctx.output_root.parents)
            save_choices(root,[2,3])
            self.assertEqual(read_choices(root,[1,2,3]),[2,3])
            save_choices(root,[])
            self.assertEqual(read_choices(root,[1,2,3]),[])

    def test_loose_files_are_isolated(self):
        from webapp.project_setup import register_loose, loose_files
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            src = base/"single.fa"
            src.write_text("placeholder")
            (base/"other").mkdir()
            (base/"other/skip.fa").write_text("other")
            root = register_loose(base,"batch","sample",loose_files(base))
            self.assertEqual([p.resolve() for p in (root/"input/genomes").iterdir()],[src])
            with self.assertRaises(FileExistsError):
                register_loose(base,"batch","sample",loose_files(base))
