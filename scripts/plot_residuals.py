#!/usr/bin/env python3
"""Monitoring plots from the fmt-mille residual CSV.

usage: plot_residuals.py <prefix>_residuals.csv [-o out.png] [--range 5]
Produces, per layer: residual distribution, residual vs local x, vs local y,
vs track momentum and vs azimuth (profiles of median and 68% width).
"""
import argparse, csv, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def load(fn):
    cols = {}
    with open(fn) as f:
        r = csv.DictReader(f)
        rows = list(r)
    if not rows: sys.exit('empty CSV')
    for k in rows[0]:
        try: cols[k] = np.array([float(x[k]) for x in rows])
        except ValueError: pass
    return cols

def profile(x, y, bins):
    idx = np.digitize(x, bins) - 1
    xc, med, w = [], [], []
    for i in range(len(bins) - 1):
        s = y[idx == i]
        if len(s) < 20: continue
        q16, q50, q84 = np.percentile(s, [16, 50, 84])
        xc.append(0.5 * (bins[i] + bins[i + 1])); med.append(q50); w.append(0.5 * (q84 - q16))
    return np.array(xc), np.array(med), np.array(w)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv')
    ap.add_argument('-o', '--out', default=None)
    ap.add_argument('--range', type=float, default=5.0, help='residual range (mm) for the plots')
    a = ap.parse_args()
    d = load(a.csv)
    layers = sorted(set(d['layer'].astype(int)))
    R = a.range
    fig, ax = plt.subplots(len(layers), 5, figsize=(22, 3.6 * len(layers)), squeeze=False)
    for i, L in enumerate(layers):
        m = d['layer'] == L
        res = d['resid_mm'][m]
        core = res[np.abs(res) < R]
        q16, q50, q84 = np.percentile(core, [16, 50, 84]) if len(core) else (0, 0, 0)
        ax[i, 0].hist(res, bins=200, range=(-R, R), histtype='stepfilled', alpha=0.6)
        ax[i, 0].set_title('layer %d: n=%d median=%.3f mm sig68=%.3f mm' % (L, len(res), q50, 0.5 * (q84 - q16)), fontsize=10)
        ax[i, 0].set_xlabel('residual = centroid - track [mm]')
        ax[i, 0].axvline(0, color='k', lw=0.8)
        for j, (key, lab, bins) in enumerate([('lx_cm', 'local x [cm]', np.linspace(-19, 19, 39)),
                                              ('ly_cm', 'local y [cm]', np.linspace(-19, 19, 39)),
                                              ('p', 'p [GeV]', np.linspace(0.5, 8, 31)),
                                              ('phi', 'phi [deg]', np.linspace(-180, 180, 37))]):
            x = d[key][m]
            sel = np.abs(res) < R
            ax[i, j + 1].hist2d(x[sel], res[sel], bins=[bins, 60], range=[[bins[0], bins[-1]], [-R, R]], cmap='Blues')
            xc, med, w = profile(x[sel], res[sel], bins)
            ax[i, j + 1].errorbar(xc, med, yerr=w, fmt='o-', color='r', ms=3, lw=1, capsize=2)
            ax[i, j + 1].axhline(0, color='k', lw=0.8)
            ax[i, j + 1].set_xlabel(lab); ax[i, j + 1].set_ylabel('residual [mm]')
    fig.tight_layout()
    out = a.out or a.csv.replace('_residuals.csv', '_residuals.png')
    fig.savefig(out, dpi=90)
    print('wrote', out)

if __name__ == '__main__':
    main()
