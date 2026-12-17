#!/usr/bin/env python3
"""Paired comparison of FMT-refit vertex consistency between alignment tables.

usage: vertex_paired.py --ref LABEL [--sample-sets a,b,...] [--boot 300] [--pid 11] label1=refit1.csv label2=refit2.csv ...

All CSVs come from fmt_refit_vertex.groovy on the same events, so row i is the same DC track in every file. The
tracks are the electrons (pid, forward status, |chi2pid| < 5, vertex within 2 cm of the axis). A track enters the
common sample if its FMT refit exists and has |vz_fmt - vz_dc| < 5 cm in every set named by --sample-sets (default:
all sets; name only the sets being compared, so that a much worse table, e.g. the CCDB one, does not choose the
sample). A set outside --sample-sets is evaluated on the common sample tracks where its own refit passes.
For every set the script prints the number of tracks, the median FMT-refit chi2, the median of vz_fmt - vz_dc (the
offset of the whole distribution: the only one of the three numbers that sees a z shift of the alignment) and the
68 % half-width of vz_fmt - vz_dc (blind to a shift), and for every set other than --ref the difference of all three
to the reference set on the full sample, with the error from a paired bootstrap (the same resampled tracks in every set). This measures the FMT
refit relative to the DC vertex, not absolute geometry: the DC vertex error is part of the width and its bias is
part of the offset. An absolute answer needs the target walls (vertex_compare.py --edges, many more events).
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
    ap.add_argument('--sample-sets', default=None, help='comma-separated labels that define the common sample (default: all)')
    a = ap.parse_args()
    D = {}
    for s in a.sets:
        label, fn = s.split('=', 1); D[label] = load(fn, a.pid)
    if a.ref not in D: ap.error('--ref must be one of the labels')
    n = len(D[a.ref]['vz_dc'])
    for k, d in D.items():
        if len(d['vz_dc']) != n or not np.allclose(d['vz_dc'], D[a.ref]['vz_dc']):
            raise SystemExit('the DC columns of %s differ from %s: the files are not paired' % (k, a.ref))
    def passes(d): return np.isfinite(d['vz_fmt']) & (np.abs(d['vz_fmt'] - d['vz_dc']) < 5)
    names = list(D) if a.sample_sets is None else a.sample_sets.split(',')
    for k in names:
        if k not in D: ap.error('--sample-sets: unknown label %s' % k)
    ok = np.ones(n, bool)
    for k in names: ok &= passes(D[k])
    idx = np.where(ok)[0]
    print('%d DC electrons, %d in the common sample (refit passes in: %s)' % (n, len(idx), ', '.join(names)))
    def stat(d, ix):
        ix = ix[passes(d)[ix]]
        dv = d['vz_fmt'][ix] - d['vz_dc'][ix]
        return (np.median(d['chi2_fmt'][ix]), np.median(dv), half68(dv), len(ix))
    rng = np.random.default_rng(a.seed)
    boots = {k: [] for k in D}
    for _ in range(a.boot):
        ix = rng.choice(idx, len(idx))
        for k, d in D.items(): boots[k].append(stat(d, ix))
    boots = {k: np.array(v) for k, v in boots.items()}
    ref_stat = np.array(stat(D[a.ref], idx)[:3])
    for k, d in D.items():
        c, m, w, nk = stat(d, idx)
        line = '  %-14s n %5d  median chi2 %5.2f  median dvz %+.4f cm  half-width %.3f cm' % (k, nk, c, m, w)
        if k != a.ref:
            # the difference is the full-sample one; only its error comes from the paired bootstrap
            diff = np.array([c, m, w]) - ref_stat
            err = (boots[k][:, :3] - boots[a.ref][:, :3]).std(axis=0)
            line += '  | vs %s: dchi2 %+.2f+-%.2f, dmedian %+.4f+-%.4f, dwidth %+.4f+-%.4f' % (
                a.ref, diff[0], err[0], diff[1], err[1], diff[2], err[2])
        print(line)


if __name__ == '__main__':
    main()
