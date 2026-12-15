"""The converter must reject incomplete solves before publishing an alignment table."""

import pathlib
import subprocess
import sys
import tempfile
import unittest


SCRIPT = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "pede_to_ccdb.py"


class PedeConversionSafetyTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = pathlib.Path(self.tmp.name)
        (self.root / "align.txt").write_text("0 1 0 1 2 3 0 0 4\n")
        (self.root / "labels.txt").write_text(
            "# label layer param unit current_value angle_deg\n"
            "11 1 dX mm 1 0\n12 1 dY mm 2 0\n"
        )
        (self.root / "steer.txt").write_text(
            "Cfiles\ninput.bin\n\nParameter\n"
            "11 0.0 0\n12 0.0 -1\n\nmethod inversion\nend\n"
        )

    def convert(self, result):
        (self.root / "result.res").write_text(result)
        return subprocess.run(
            [sys.executable, str(SCRIPT), "-r", str(self.root / "result.res"),
             "-l", str(self.root / "labels.txt"), "-a", str(self.root / "align.txt"),
             "-o", str(self.root / "out"), "--steer", str(self.root / "steer.txt")],
            capture_output=True, text=True,
        )

    def test_missing_floated_label_does_not_publish_table(self):
        proc = self.convert(" Parameter\n12 0 -1\n")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("floated labels absent", proc.stderr)
        self.assertFalse((self.root / "out_align_out.txt").exists())

    def test_nonfinite_floated_label_does_not_publish_table(self):
        proc = self.convert(" Parameter\n11 NaN 0 NaN 0.1\n12 0 -1\n")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("non-finite", proc.stderr)
        self.assertFalse((self.root / "out_align_out.txt").exists())

    def test_valid_floated_label_allows_absent_fixed_label(self):
        proc = self.convert(" Parameter\n11 0.5 0 0.5 0.1\n")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("1.5000 2.0000", (self.root / "out_align_out.txt").read_text())


if __name__ == "__main__":
    unittest.main()
