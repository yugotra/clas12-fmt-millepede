"""average_align.py must average angles on the circle and keep translations linear."""

import pathlib
import subprocess
import sys
import tempfile
import unittest


SCRIPT = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "average_align.py"


def table(rotz_disk1, dx=1.0):
    return ("# sector layer component deltaX deltaY deltaZ rotX rotY rotZ\n"
            "0 1 0 %g 0 0 0 0 %g\n" % (dx, rotz_disk1))


class AverageAlignTest(unittest.TestCase):
    def run_avg(self, a, b):
        with tempfile.TemporaryDirectory() as d:
            root = pathlib.Path(d)
            (root / "a.txt").write_text(a)
            (root / "b.txt").write_text(b)
            proc = subprocess.run(
                [sys.executable, str(SCRIPT), "-o", str(root / "out.txt"),
                 "a=" + str(root / "a.txt"), "b=" + str(root / "b.txt")],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            row = [l for l in (root / "out.txt").read_text().splitlines() if not l.startswith("#")][0]
            return [float(x) for x in row.split()[3:9]]

    def test_rotation_across_the_180_degree_jump(self):
        # 179.55 and -179.45 deg are 1.0 deg apart on the circle; their mean is 180.05 = -179.95
        out = self.run_avg(table(179.55), table(-179.45))
        self.assertAlmostEqual(out[5], -179.95, places=3)

    def test_rotation_without_jump_is_plain_mean(self):
        out = self.run_avg(table(-0.45), table(-0.85))
        self.assertAlmostEqual(out[5], -0.65, places=3)

    def test_translation_is_linear(self):
        out = self.run_avg(table(0.0, dx=1.0), table(0.0, dx=3.0))
        self.assertAlmostEqual(out[0], 2.0, places=3)


if __name__ == "__main__":
    unittest.main()
