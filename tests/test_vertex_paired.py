import csv, os, subprocess, sys, tempfile, unittest
try:
    import numpy as np
except ImportError:
    np = None

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts', 'vertex_paired.py')


def write(fn, vz_dc, vz_fmt):
    cols = ['pid', 'status', 'chi2pid', 'vx', 'vy', 'vz_dc', 'vz_fmt', 'chi2_fmt']
    with open(fn, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(cols)
        for a, b in zip(vz_dc, vz_fmt): w.writerow([11, 2100, 0.1, 0.0, 0.0, a, b, 1.0])


@unittest.skipIf(np is None, 'numpy not installed')
class VertexPaired(unittest.TestCase):
    def test_offset_is_seen_and_width_is_not(self):
        rng = np.random.default_rng(1)
        n = 3000
        dc = rng.normal(-5, 1.5, n)
        noise = rng.normal(0, 0.6, n)
        with tempfile.TemporaryDirectory() as d:
            write(d + '/ref.csv', dc, dc + noise)
            write(d + '/shift.csv', dc, dc + noise + 0.05)   # the whole distribution moved by 0.5 mm
            out = subprocess.run([sys.executable, '-I', SCRIPT, '--ref', 'ref', '--boot', '100',
                                  'ref=' + d + '/ref.csv', 'shift=' + d + '/shift.csv'],
                                 capture_output=True, text=True, check=True).stdout
        line = [l for l in out.splitlines() if l.strip().startswith('shift')][0]
        dmed = float(line.split('dmedian')[1].split('+-')[0]); dwid = float(line.split('dwidth')[1].split('+-')[0])
        self.assertAlmostEqual(dmed, 0.05, delta=0.01)
        self.assertAlmostEqual(dwid, 0.0, delta=0.005)


if __name__ == '__main__':
    unittest.main()
