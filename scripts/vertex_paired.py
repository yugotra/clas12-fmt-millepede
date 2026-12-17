#!/usr/bin/env python3
"""Paired comparison of FMT-refit vertex consistency between alignment tables.

usage: vertex_paired.py --ref LABEL [--boot 300] [--pid 11] label1=refit1.csv label2=refit2.csv ...

All CSVs come from fmt_refit_vertex.groovy on the same events, so row i is the same DC track in every file. The
sample is the electrons (pid, forward status, |chi2pid| < 5, vertex within 2 cm of the axis) whose FMT refit exists
in every file and has |vz_fmt - vz_dc| < 5 cm. For every set the script prints the median FMT-refit chi2 and the
68 % half-width of vz_fmt - vz_dc, and for every set other than --ref the paired bootstrap difference of both to
the reference set (the same resampled tracks in every set). This measures consistency of the FMT refit with the DC
vertex, not absolute geometry; the DC vertex error is part of the width.
"""
import argparse, csv
import numpy as np


def load(fn, pid):
    rows = list(csv.DictReader(open(fn)))
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    st = np.abs(d['status'])
    sel = (d['pid'] == pid) & (st >= 2000) & (st < 3000) & (np.abs(d['chi2pid']) < 5) & (np.hypot(d['vx'], d['vy']) < 2)
    return {k: v[sel] for k, v in d.items()}


def half68(x):
    q = np.percentile(x, [16, 84]); return 0.5 * (q[1] - q[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('sets', nargs='+'); ap.add_argument('--ref', required=True)
    ap.add_argument('--boot', type=int, default=300); ap.add_argument('--pid', type=int, default=11)
    ap.add_argument('--seed', type=int, default=7)
    a = ap.parse_args()
    D = {}
    for s in a.sets:
        label, fn = s.split('=', 1); D[label] = load(fn, a.pid)
    if a.ref not in D: ap.error('--ref must be one of the labels')
    n = len(D[a.ref]['vz_dc'])
    for k, d in D.items():
        if len(d['vz_dc']) != n or not np.allclose(d['vz_dc'], D[a.ref]['vz_dc']):
            raise SystemExit('the DC columns of %s differ from %s: the files are not paired' % (k, a.ref))
    ok = np.ones(n, bool)
    for d in D.values(): ok &= np.isfinite(d['vz_fmt']) & (np.abs(d['vz_fmt'] - d['vz_dc']) < 5)
    idx = np.where(ok)[0]
    print('%d DC electrons, %d with a refit in every set' % (n, len(idx)))
    stat = lambda d, ix: (np.median(d['chi2_fmt'][ix]), half68(d['vz_fmt'][ix] - d['vz_dc'][ix]))
    rng = np.random.default_rng(a.seed)
    boots = {k: [] for k in D}
    for _ in range(a.boot):
        ix = rng.choice(idx, len(idx))
        for k, d in D.items(): boots[k].append(stat(d, ix))
    boots = {k: np.array(v) for k, v in boots.items()}
    for k, d in D.items():
        c, w = stat(d, idx)
        line = '  %-8s median chi2_fmt %6.2f  68%% half-width of vz_fmt-vz_dc %.3f cm' % (k, c, w)
        if k != a.ref:
            dc = boots[k][:, 0] - boots[a.ref][:, 0]; dw = boots[k][:, 1] - boots[a.ref][:, 1]
            line += '  | vs %s: dchi2 %+.2f+-%.2f, dwidth %+.4f+-%.4f' % (a.ref, dc.mean(), dc.std(), dw.mean(), dw.std())
        print(line)


if __name__ == '__main__':
    main()
