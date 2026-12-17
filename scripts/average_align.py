#!/usr/bin/env python3
"""Average alignment tables with equal weight, and report their spread.

usage: average_align.py -o out.txt [-w 1,1] label1=table1.txt label2=table2.txt [...]

Why this exists: the fitted disk z depends on the torus polarity, so the constants for a run period are
the average over polarities. Rotation angles are averaged on the circle (a disk-1 rotZ of 179.55 and
-180.45 deg is the same value). Fitting all runs in one pass weights them by their number of measurements,
which leaves a fraction of the polarity bias equal to the imbalance; averaging the separate fits weights
them equally by construction. The half-spread printed per parameter is a useful systematic estimate: for
a pair of opposite polarities it is half the polarity swing.
"""
import argparse, sys

PARAMS = ['deltaX', 'deltaY', 'deltaZ', 'rotX', 'rotY', 'rotZ']
UNITS  = ['mm', 'mm', 'mm', 'deg', 'deg', 'deg']

def unwrap(v, ref):
    """v shifted by a multiple of 360 deg to lie within 180 deg of ref."""
    return v - 360.0 * round((v - ref) / 360.0)

def wrap(v):
    """v shifted by a multiple of 360 deg into (-180, 180]."""
    w = v - 360.0 * round(v / 360.0)
    return 180.0 if w <= -180.0 else w

def read_align(fn):
    out = {}
    for line in open(fn):
        s = line.strip()
        if not s or s[0] in '#!':
            continue
        t = s.split()
        if len(t) < 9:
            continue
        out[int(t[1])] = [float(x) for x in t[3:9]]
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('tables', nargs='+', help='label=file.txt')
    ap.add_argument('-o', '--out', required=True)
    ap.add_argument('-w', '--weights', default=None, help='comma-separated weights (default: equal)')
    a = ap.parse_args()

    labels, tabs = [], []
    for spec in a.tables:
        label, fn = spec.split('=', 1) if '=' in spec else (spec, spec)
        labels.append(label); tabs.append(read_align(fn))
    n = len(tabs)
    w = [float(x) for x in a.weights.split(',')] if a.weights else [1.0] * n
    if len(w) != n:
        sys.exit('number of weights does not match number of tables')
    wsum = sum(w)

    layers = sorted(set().union(*[set(t) for t in tabs]))
    avg = {}
    print('%-6s %-8s %-6s' % ('layer', 'param', 'unit') + ''.join('%12s' % l[:11] for l in labels)
          + '%12s%12s' % ('average', 'half-spread'))
    for L in layers:
        avg[L] = [0.0] * 6
        for k in range(6):
            vals = [t.get(L, [0.0] * 6)[k] for t in tabs]
            if k >= 3:
                # angles are periodic: 179.55 and -180.45 are the same disk-1 frame. Unwrap every value to
                # within 180 deg of the first table's before averaging, then wrap the mean to (-180, 180].
                vals = [unwrap(v, vals[0]) for v in vals]
            m = sum(v * wi for v, wi in zip(vals, w)) / wsum
            if k >= 3:
                m = wrap(m)
            avg[L][k] = m
            spread = (max(vals) - min(vals)) / 2
            if any(abs(v) > 1e-9 for v in vals) or spread > 0:
                print('%-6d %-8s %-6s' % (L, PARAMS[k], UNITS[k]) + ''.join('%12.4f' % v for v in vals)
                      + '%12.4f%12.4f' % (m, spread))
    with open(a.out, 'w') as f:
        f.write('# average of: ' + ', '.join('%s (weight %g)' % (l, wi) for l, wi in zip(labels, w)) + '\n')
        f.write('# sector layer component deltaX[mm] deltaY[mm] deltaZ[mm] rotX[deg] rotY[deg] rotZ[deg]\n')
        for L in layers:
            f.write('0 %d 0 %s\n' % (L, ' '.join('%.4f' % v for v in avg[L])))
    print('wrote', a.out)

if __name__ == '__main__':
    main()
