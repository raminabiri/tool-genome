import tempfile
import unittest
from pathlib import Path
from maintenance.storage import attach


class Storage(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.code, self.a, self.b = [Path(tmp.name) / s for s in ["code", "data a", "data b"]]
        for path in (self.code, self.a, self.b):
            path.mkdir()

    def test_reopen(self):
        for _ in range(2):
            self.assertEqual(attach(self.code, projects=self.a, databases=self.b)["projects"], str(self.a))

    def test_existing(self):
        (self.code / "databases").mkdir()
        with self.assertRaises(FileExistsError):
            attach(self.code, projects=self.a, databases=self.b)
        self.assertFalse((self.code / "projects").exists())

    def test_overlap(self):
        with self.assertRaises(ValueError):
            attach(self.code, projects=self.a, databases=self.a)
