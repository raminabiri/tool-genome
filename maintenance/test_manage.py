import tempfile
import unittest
from pathlib import Path
from maintenance.manage import active, switch, snapshot


class Maintenance(unittest.TestCase):
    def test_upgrade_and_rollback(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            first, second = [base/"releases"/k for k in ("one", "two")]
            for folder in (first, second):
                folder.mkdir(parents=True)
                (folder/".ready").touch()
                switch(base, folder)
            self.assertEqual(active(base, "current"), second)
            switch(base, active(base, "previous"))
            self.assertEqual(active(base, "current"), first)
            with self.assertRaises(ValueError):
                switch(base, base/"releases"/"broken")
            self.assertEqual(active(base, "current"), first)

    def test_settings_backup(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/".streamlit").mkdir()
            (root/".streamlit/config.toml").write_text("test")
            (root/"VERSION").write_text("sample")
            snapshot(root, root/"backup")
            self.assertEqual((root/"backup/config.toml").read_text(), "test")
