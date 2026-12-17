#!/usr/bin/env python3
"""Correlated-error toy study of the reference-track prior (diag vs TBCovMat-style covariance).

Every (scenario, prior, seed) is one run of scripts/run_alignment.sh on the toy with
toy.corr.enable=true; the same seed gives the same events for every prior, so the priors are compared
on identical data. Prints, per scenario and prior, the mean bias (fit - truth) and the scatter over
seeds of the fitted constants, and the mean error reported by pede.

usage: toy_corr_study.py -w WORKDIR [-s NSEEDS] [-e NEVENTS] [-n NITER] [-j JOBS] [--scenarios a,b] [--out results.json]
needs PEDE in the environment and a built jar (./build.sh).
"""
import argparse, concurrent.futures as cf, hashlib, json, math, os, re, statistics, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

BASE = [
    '--toy.corr.enable=true', '--toy.corr.sigmaX_mm=2.1', '--toy.corr.sigmaSlope_mrad=0.57',
    '--toy.corr.rho=-0.95', '--toy.corr.spread=0.3',
    '--nuisance.sector=false', '--nuisance.sectorScale=false', '--nuisance.sectorRot=false', '--nuisance.sectorQP=false',
    '--pede.rigidZ=true',
]
# claimed-covariance inflation (sigma ratio) and a systematic radial shift of the reference track
SCENARIOS = {
    'exact':      ['--toy.corr.claimInflation=1.0'],
    'wide':       ['--toy.corr.claimInflation=2.3'],
    'wide+0.5':   ['--toy.corr.claimInflation=2.3', '--toy.bias.radial_mm=0.5'],
    'wide-0.5':   ['--toy.corr.claimInflation=2.3', '--toy.bias.radial_mm=-0.5'],
    # 10 % of the tracks have a 3 times wider true error than claimed (non-Gaussian tails)
    'tails':      ['--toy.corr.claimInflation=2.3', '--toy.corr.tailFrac=0.1', '--toy.corr.tailScale=3'],
    'tails+0.5':  ['--toy.corr.claimInflation=2.3', '--toy.corr.tailFrac=0.1', '--toy.corr.tailScale=3', '--toy.bias.radial_mm=0.5'],
}


def truth_opts(tr):
    """toy.true.L1..L3 options for the injected truth tr = (dX, dY, dZ, rotZ1, rotZ2, rotZ3), one rigid stack"""
    return ['--toy.true.L%d=%g,%g,%g,0,0,%g' % (i + 1, tr[0], tr[1], tr[2], tr[3 + i]) for i in range(3)]


PRIORS = {}
for k in (0.5, 1, 2, 4):
    PRIORS['diag x%g' % k] = ['--track.sigmaXY_mm=%g' % (1.0 * k), '--track.sigmaXY_msGeV_mm=%g' % (2.0 * k),
                              '--track.sigmaSlope_mrad=%g' % (1.0 * k), '--track.sigmaSlope_msGeV_mrad=%g' % (1.0 * k)]
for s in (0.05, 0.19, 0.5, 1, 2):
    PRIORS['cov x%g' % s] = ['--track.prior=cov', '--track.cov.scale=%g' % s]


def parse_run(work, niter):
    out = {}
    rows = {}
    for line in open(os.path.join(work, 'it%d_align_out.txt' % niter)):
        if line.startswith('#'): continue
        f = line.split()
        if f[0] == '0' and f[2] == '0' and 1 <= int(f[1]) <= 3:
            rows[int(f[1])] = [float(v) for v in f[3:]]
    out['dX'], out['dY'] = rows[1][0], rows[1][1]
    out['dZ1'], out['dZ2'], out['dZ3'] = rows[1][2], rows[2][2], rows[3][2]
    out['dZ'] = (rows[1][2] + rows[2][2] + rows[3][2]) / 3
    out['rotZ1'], out['rotZ2'], out['rotZ3'] = rows[1][5], rows[2][5], rows[3][5]
    err = {}
    for line in open(os.path.join(work, 'it%d.res' % niter)):
        f = line.split()
        if len(f) >= 5 and f[0].isdigit() and float(f[2]) >= 0:
            err[int(f[0])] = float(f[4])
    out['e_dZ1'] = err.get(13, float('nan')); out['e_dX'] = err.get(1, float('nan')); out['e_dY'] = err.get(2, float('nan'))
    out['e_rotZ1'] = err.get(16, float('nan'))
    return out


ENV_TAG = ''


def env_tag():
    """hash of the files that define a run besides its options: the toy config and the built jar (any rebuild changes it)"""
    h = hashlib.sha1()
    for f in (os.path.join(REPO, 'config/toy.properties'), os.path.join(REPO, 'target/fmt-mille.jar')):
        h.update(open(f, 'rb').read() if os.path.exists(f) else b'missing')
    return h.hexdigest()


def one(args):
    root, scen, prior, seed, nev, niter, extra, tr = args
    opts = BASE + truth_opts(tr) + SCENARIOS[scen] + PRIORS[prior] + extra + ['--toy.seed=%d' % seed]
    # the directory name carries a hash of everything that defines the run, so that a changed --truth, --extra, event
    # count or iteration count never picks up the fits of an earlier call in the same -w
    tag = hashlib.sha1(('\0'.join(opts + [str(nev), str(niter)]) + ENV_TAG).encode()).hexdigest()[:8]
    work = os.path.join(root, '%s__%s__s%d__%s' % (scen.replace(' ', '_'), prior.replace(' ', '_'), seed, tag))
    cmd = [os.path.join(HERE, 'run_alignment.sh'), '-c', os.path.join(REPO, 'config/toy.properties'), '-w', work, '-n', str(niter)]
    for o in opts:
        cmd += ['-x', o]
    cmd.append('toy:%d' % nev)
    if not os.path.exists(os.path.join(work, 'it%d_align_out.txt' % niter)):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            return (scen, prior, seed, None, r.stderr[-500:])
    return (scen, prior, seed, parse_run(work, niter), None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-w', required=True); ap.add_argument('-s', type=int, default=12); ap.add_argument('-e', type=int, default=20000)
    ap.add_argument('-n', type=int, default=4); ap.add_argument('-j', type=int, default=6)
    ap.add_argument('--scenarios', default='exact,wide,wide+0.5,wide-0.5'); ap.add_argument('--out', default=None)
    ap.add_argument('--priors', default=None, help='comma-separated subset of the prior labels, e.g. "diag x1,cov x1"')
    ap.add_argument('--extra', default='', help='extra fmt-mille options appended to every run, comma-separated, e.g. --toy.noiseClusters=0,--toy.quantizeStrips=false')
    ap.add_argument('--truth', default='0.8,-0.5,1.5,0.3,-0.4,0.15', help='injected dX,dY,dZ,rotZ1,rotZ2,rotZ3 [mm, mm, mm, deg]; the stack is rigid (equal dX, dY, dZ)')
    ap.add_argument('--seed0', type=int, default=1, help='first toy seed; seeds are seed0 .. seed0+s-1')
    a = ap.parse_args()
    tr = tuple(float(x) for x in a.truth.split(','))
    global ENV_TAG
    ENV_TAG = env_tag()   # once per call, so a rebuild during a run does not split it
    assert len(tr) == 6, '--truth needs six numbers'
    os.makedirs(a.w, exist_ok=True)
    scens = a.scenarios.split(',')
    extra = [x for x in a.extra.split(',') if x]
    priors = [x for x in a.priors.split(',')] if a.priors else list(PRIORS)
    jobs = [(a.w, sc, pr, sd, a.e, a.n, extra, tr) for sc in scens for pr in priors for sd in range(a.seed0, a.seed0 + a.s)]
    res = {}
    with cf.ThreadPoolExecutor(a.j) as ex:
        for scen, prior, seed, r, err in ex.map(one, jobs):
            if r is None:
                print('FAILED', scen, prior, seed, err, file=sys.stderr); continue
            res.setdefault(scen, {}).setdefault(prior, []).append(r)
    if a.out: json.dump(res, open(a.out, 'w'), indent=1)
    cols = [('dZ', tr[2]), ('dX', tr[0]), ('dY', tr[1]), ('rotZ1', tr[3])]
    for scen in scens:
        print('\n== scenario %s (%d seeds x %d events), truth %s ==' % (scen, a.s, a.e, a.truth))
        print('%-10s %s' % ('prior', '  '.join('%-27s' % ('%s bias+-sd [pede err]' % c) for c, _ in cols)))
        for prior in priors:
            rs = res.get(scen, {}).get(prior, [])
            if not rs: continue
            cells = []
            for c, t in cols:
                v = [r[c] - t for r in rs]
                e = [r.get('e_' + (c if c != 'dZ' else 'dZ1')) for r in rs]
                e = statistics.mean(x for x in e if x == x) if any(x == x for x in e) else float('nan')
                cells.append('%+7.3f+-%5.3f [%5.3f]       ' % (statistics.mean(v), statistics.stdev(v) if len(v) > 1 else 0, e))
            print('%-10s %s' % (prior, ' '.join(cells)))


if __name__ == '__main__':
    main()
