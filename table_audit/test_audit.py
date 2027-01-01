import tempfile
import unittest
from pathlib import Path
from table_audit.audit import audit, summarize


class Tests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.p = Path(tmp.name) / "inventory.tsv"

    def test_counts(self):
        self.p.write_text("item\tcolor\na\tred\na\tred\na\tblue\nb\tNA\n\tred\n")
        r = audit(self.p, "item", ["color"])
        self.assertEqual([r[k] for k in ("rows","complete_rows","duplicate_rows",
                         "repeated_key_rows","conflicting_keys")], [5,3,1,2,1])
        self.assertEqual(r["missing"], {"item":1,"color":1})
        self.assertIn("metadata: 1", summarize(r))

    def test_invalid(self):
        for data in ("", "x\tx\n", "x\ny\tz\n"):
            self.p.write_text(data)
            with self.assertRaises(ValueError):
                audit(self.p)

    def test_csv(self):
        p = self.p.with_suffix(".csv")
        p.write_text('item,color\n"box, large",red\n')
        self.assertEqual(audit(p)["complete_rows"], 1)
        with self.assertRaises(ValueError):
            audit(p, "unknown")
