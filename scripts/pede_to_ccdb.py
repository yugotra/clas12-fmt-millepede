#!/usr/bin/env python3
"""Turn the pede solution (millepede.res) into updated FMT alignment constants.

usage: pede_to_ccdb.py -r millepede.res -l <prefix>_labels.txt -a <prefix>_align_in.txt -o out_prefix
          [--expect file.txt]   compare the corrections with an expected table (closure tests)
          [--steer steer.txt]   require every floated steering label in the result

Outputs:  <out>_align_out.txt  (CCDB /geometry/fmt/alignment format, mm and degrees)
          <out>_corrections.txt (label, layer, param, old, delta, error, new)
"""
import argparse, json, math, sys

PARAMS = ['dX', 'dY', 'dZ', 'rotX', 'rotY', 'rotZ']
CCDB   = ['deltaX', 'deltaY', 'deltaZ', 'rotX', 'rotY', 'rotZ']

def read_align(fn):
    out = {}
    for line in open(fn):
        s = line.strip()
        if not s or s[0] in '#!': continue
        t = s.split()
        if len(t) < 9: continue
        out[int(t[1])] = [float(x) for x in t[3:9]]
    return out

def read_nuisance(fn):
    out = {}
    for line in open(fn):
        s = line.strip()
        if not s or s.startswith('#'): continue
        t = s.split()
        out[int(t[0])] = [float(x) for x in t[1:9]] + [0.0] * (8 - len(t[1:9]))
    return out

def read_labels(fn):
    labels = {}
    for line in open(fn):
        s = line.strip()
        if not s or s.startswith('#'): continue
        t = s.split()
        lab = int(t[0]); layer = int(t[1]); param = t[2]
        labels.setdefault(lab, dict(param=param, layers=set()))['layers'].add(layer)
    return labels

def read_res(fn):
    res = {}
    with open(fn) as f:
        first = True
        for line in f:
            if first: first = False; continue
            t = line.split()
            if len(t) < 3: continue
            lab = int(t[0]); val = float(t[1]); pre = float(t[2])
            err = float(t[4]) if len(t) >= 5 else float('nan')
            if lab in res: raise ValueError('duplicate label %d in %s' % (lab, fn))
            res[lab] = (val, pre, err)
    return res

def read_floated_labels(fn):
    """Read the labels that the generated steering file asks pede to solve."""
    floated = set()
    in_parameters = False
    for line in open(fn):
        s = line.strip()
        if s == 'Parameter':
            in_parameters = True
            continue
        if not in_parameters:
            continue
        if not s:
            break
        t = s.split('!', 1)[0].split()
        if len(t) < 3:
            raise ValueError('malformed Parameter row in %s: %s' % (fn, s))
        if float(t[2]) >= 0:
            floated.add(int(t[0]))
    if not in_parameters or not floated:
        raise ValueError('no floated Parameter labels found in %s' % fn)
    return floated

def validate_solution(labels, res, steer):
    floated = read_floated_labels(steer)
    unknown = floated - labels.keys()
    missing = floated - res.keys()
    unexpected = res.keys() - labels.keys()
    if unknown:
        raise ValueError('floated steering labels absent from label table: %s' % sorted(unknown))
    if missing:
        raise ValueError('floated labels absent from pede result: %s' % sorted(missing))
    if unexpected:
        raise ValueError('pede result has labels absent from label table: %s' % sorted(unexpected))
    for lab, (val, pre, err) in res.items():
        if not math.isfinite(val) or not math.isfinite(pre):
            raise ValueError('non-finite pede value or presigma for label %d' % lab)
        if lab in floated and (pre < 0 or not math.isfinite(err) or err <= 0):
            raise ValueError('invalid floated pede result for label %d (presigma=%g error=%g)' % (lab, pre, err))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-r', '--res', required=True)
    ap.add_argument('-l', '--labels', required=True)
    ap.add_argument('-a', '--align', required=True)
    ap.add_argument('-o', '--out', required=True)
    ap.add_argument('--expect', default=None)
    ap.add_argument('--nuisance', default=None, help='nuisance offsets already applied by fmt-mille (previous iteration)')
    ap.add_argument('--steer', default=None, help='steering file; require every floated label to have a finite pede solution')
    a = ap.parse_args()
    labels = read_labels(a.labels)
    res = read_res(a.res)
    if a.steer:
        try:
            validate_solution(labels, res, a.steer)
        except ValueError as exc:
            ap.error(str(exc))
    old = read_align(a.align)
    new = {L: list(v) for L, v in old.items()}
    expect = read_align(a.expect) if a.expect else None
    rows = []
    NUIS = ('secX', 'secY', 'secQPX', 'secQPY', 'secZ', 'secR', 'shear1', 'shear2')
    nuis = {s: [0.0] * 8 for s in range(0, 7)}
    nuis_old = read_nuisance(a.nuisance) if a.nuisance else {}
    for s in nuis_old: nuis[s] = list(nuis_old[s])
    nuis_rows = []
    for lab in sorted(labels):
        p = labels[lab]['param']
        if p in NUIS:
            if lab not in res: continue
            val, pre, err = res[lab]
            s = min(labels[lab]['layers']); k = NUIS.index(p)
            nuis_rows.append((s, p, nuis[s][k], val, err))
            nuis[s][k] += val
            continue
        k = PARAMS.index(p)
        if lab not in res:
            continue
        val, pre, err = res[lab]
        fixed = pre < 0
        for L in sorted(labels[lab]['layers']):
            o = old.get(L, [0] * 6)[k]
            new.setdefault(L, [0] * 6)
            new[L][k] = o + val
            row = dict(label=lab, layer=L, param=p, old=o, delta=val, error=err, new=o + val, fixed=fixed)
            if expect is not None:
                row['expected'] = expect.get(L, [0] * 6)[k]
                row['pull'] = (val - row['expected']) / err if err == err and err > 0 else float('nan')
            rows.append(row)
    unit = lambda p: 'mm' if p.startswith('d') else 'deg'
    with open(a.out + '_corrections.txt', 'w') as f:
        hdr = '%6s %5s %5s %4s %10s %10s %10s %10s' % ('label', 'layer', 'param', 'unit', 'old', 'delta', 'error', 'new')
        if expect is not None: hdr += ' %10s %8s' % ('expected', 'pull')
        print(hdr); f.write(hdr + '\n')
        for r in rows:
            s = '%6d %5d %5s %4s %10.4f %10.4f %10.4f %10.4f' % (r['label'], r['layer'], r['param'], unit(r['param']), r['old'], r['delta'], r['error'], r['new'])
            if r['fixed']: s += '  (fixed)'
            if expect is not None: s += ' %10.4f %8.2f' % (r['expected'], r['pull'])
            print(s); f.write(s + '\n')
    with open(a.out + '_align_out.txt', 'w') as f:
        f.write('# updated FMT alignment constants = %s + pede corrections from %s\n' % (a.align, a.res))
        f.write('# sector layer component deltaX[mm] deltaY[mm] deltaZ[mm] rotX[deg] rotY[deg] rotZ[deg]\n')
        for L in sorted(new):
            f.write('0 %d 0 %s\n' % (L, ' '.join('%.4f' % v for v in new[L])))
    if nuis_rows:
        with open(a.out + '_nuisance.txt', 'w') as f:
            f.write('# DC-sector reference-track offsets to apply to the tracks (nuisance parameters), cumulative\n')
            f.write('# sector ox_mm oy_mm qpx_mmGeV qpy_mmGeV zscale_mm rot_10mrad shear1 shear2   (row 0: global shear terms, mm per 10 cm)\n')
            for s in range(0, 7): f.write('%d %s\n' % (s, ' '.join('%.4f' % v for v in nuis[s])))
        print('DC-sector track offsets (nuisance):')
        for s, p, o, val, err in nuis_rows:
            print('  sector %d %-6s old %8.4f delta %8.4f +- %7.4f  new %8.4f' % (s, p, o, val, err, o + val))
        print('wrote', a.out + '_nuisance.txt')
    json.dump(dict(rows=rows, nuisance=nuis, new={L: dict(zip(CCDB, v)) for L, v in new.items()}), open(a.out + '_corrections.json', 'w'), indent=1)
    print('wrote', a.out + '_align_out.txt')

if __name__ == '__main__':
    main()
