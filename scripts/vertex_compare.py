#!/usr/bin/env python3
"""Compare DC and FMT-refit vertex distributions for several alignment sets.

usage: vertex_compare.py -o out.png label1=refit1.csv [label2=refit2.csv ...] [--zmin -12 --zmax 6]
                         [--peak z0 | --edges zUp,zDown] [--pid 11]
For each CSV (from fmt_refit_vertex.groovy) the electron sample (pid, forward status 2xxx, |chi2pid|<5)
is histogrammed in vz for the DC track and the FMT-refit track.

  thin target (foil): a Gaussian + linear background is fitted around the peak (auto-detected from the
  FMT histogram or given with --peak) and the widths are reported.
  long target (cell): --edges gives the approximate z of the upstream and downstream walls; each wall is
  fitted with a step convolved with a Gaussian, and that Gaussian width is the vertex resolution. The
  fitted wall positions also expose a bias: they should agree between the DC and the FMT refit.
"""
import argparse, csv, math, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def load(fn, pid):
    rows = list(csv.DictReader(open(fn)))
    d = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    st = np.abs(d['status'])
    sel = (d['pid'] == pid) & (st >= 2000) & (st < 3000) & (np.abs(d['chi2pid']) < 5) & (np.hypot(d['vx'], d['vy']) < 2)
    return d['vz_dc'][sel], d['vz_fmt'][sel], d['nclu'][sel], d['vz_fmtbank'][sel]

def gaus_lin(x, a, m, s, p0, p1): return a * np.exp(-0.5 * ((x - m) / s) ** 2) + p0 + p1 * (x - m)

def _linear_part(c, h, w, m, s):
    """Amplitude and linear background for fixed (m, s); returns (params, chi2)."""
    g = np.exp(-0.5 * ((c - m) / s) ** 2)
    A = np.vstack([g, np.ones_like(c), c - m]).T
    W = w[:, None]
    coef, *_ = np.linalg.lstsq(A * W, h * w, rcond=None)
    r = (A @ coef - h) * w
    return coef, float(r @ r)

def fit_peak(vals, z0, half, bw):
    """Gaussian + linear fit of a histogram peak; grid + Gauss-Newton on (mean, sigma), no scipy."""
    edges = np.arange(z0 - half, z0 + half + bw, bw)
    h, e = np.histogram(vals, bins=edges); c = 0.5 * (e[1:] + e[:-1])
    if h.sum() < 100: return None
    w = 1.0 / np.sqrt(np.maximum(h, 1.0))
    best = None
    for m in np.linspace(z0 - half / 2, z0 + half / 2, 41):
        for s in np.linspace(0.04, max(0.5, half / 2), 40):
            coef, chi2 = _linear_part(c, h, w, m, s)
            if coef[0] <= 0: continue
            if best is None or chi2 < best[0]: best = (chi2, m, s, coef)
    if best is None: return None
    chi2, m, s, coef = best
    # local refinement
    for _ in range(60):
        dm, ds = bw / 20, 0.002
        improved = False
        for cand in ((m + dm, s), (m - dm, s), (m, s + ds), (m, s - ds)):
            if cand[1] <= 0.02: continue
            co, c2 = _linear_part(c, h, w, cand[0], cand[1])
            if co[0] > 0 and c2 < chi2: chi2, m, s, coef, improved = c2, cand[0], cand[1], co, True
        if not improved: break
    # sigma error from the chi2 + 1 contour
    err = np.nan
    for ds in np.linspace(0.001, 0.4, 400):
        _, c2 = _linear_part(c, h, w, m, s + ds)
        if c2 > chi2 + 1: err = ds; break
    ndf = max(1, len(c) - 5)
    return [coef[0], m, s, coef[1], coef[2]], [np.nan, np.nan, err, np.nan, np.nan], chi2 / ndf

_erf = np.vectorize(math.erf)

def fit_edge(vals, z0, rising, half=1.2, bw=0.05):
    """Step convolved with a Gaussian, plus a flat background. Returns (sigma, position) or None."""
    edges = np.arange(z0 - half, z0 + half + bw, bw)
    h, e = np.histogram(vals, bins=edges); c = 0.5 * (e[1:] + e[:-1])
    if h.sum() < 200: return None
    w = 1.0 / np.sqrt(np.maximum(h, 1.0)); best = None
    for zc in np.linspace(z0 - half / 2, z0 + half / 2, 49):
        for s in np.linspace(0.05, 0.9, 60):
            arg = (c - zc) / (math.sqrt(2) * s)
            step = 0.5 * (1 + _erf(arg)) if rising else 0.5 * (1 - _erf(arg))
            A = np.vstack([step, np.ones_like(c)]).T
            coef, *_ = np.linalg.lstsq(A * w[:, None], h * w, rcond=None)
            if coef[0] <= 0: continue
            r = (A @ coef - h) * w; chi2 = float(r @ r)
            if best is None or chi2 < best[0]: best = (chi2, zc, s)
    return (best[2], best[1]) if best else None

def rise(v, zwall, upstream, half=2.0, bw=0.05):
    """20-80 % rise distance of a cell wall, and the pedestal beyond it as a fraction of the plateau.

    The step-plus-Gaussian fit measures the sharpness of whatever step it finds, which is not the same
    question when one set leaves a third of its tracks outside the cell: a small step on a high pedestal
    can fit narrower than a big clean one. These two numbers say it directly, and they are what the RG-D
    comparison of published widths.

    Caveat: this historical estimator passes raw, potentially non-monotone
    histogram heights as the xp axis of np.interp. Its numerical widths are
    provisional until the profile is made monotone or an edge model is used.
    """
    b = np.arange(zwall - half, zwall + half + 1e-9, bw)
    c = 0.5 * (b[1:] + b[:-1])
    h, _ = np.histogram(v, bins=b)
    h = h.astype(float)
    n = max(4, int(0.3 / bw))
    if upstream:
        ped, plat = h[:n].mean(), h[-2 * n:].mean()
        f = (h - ped) / max(1e-9, plat - ped)
        lo, hi = np.interp(0.2, f, c), np.interp(0.8, f, c)
    else:
        ped, plat = h[-n:].mean(), h[:2 * n].mean()
        f = ((h - ped) / max(1e-9, plat - ped))[::-1]
        cr = c[::-1]
        lo, hi = np.interp(0.2, f, cr), np.interp(0.8, f, cr)
    return abs(hi - lo), ped / max(1e-9, plat)


def edge_analysis(a):
    """Long-target mode: report the Gaussian smearing of both target walls for every set."""
    zup, zdn = [float(x) for x in a.edges.split(',')]
    print('%-22s %8s %24s %24s' % ('set', 'n_refit', 'upstream wall', 'downstream wall'))
    rows = []
    for i, spec in enumerate(a.sets):
        label, fn = spec.split('=', 1)
        vdc, vf, _, _ = load(fn, a.pid)
        if i == 0:
            u, d = fit_edge(vdc, zup, True), fit_edge(vdc, zdn, False)
            print('%-22s %8d   sigma %.3f at %+.2f   sigma %.3f at %+.2f   20-80%% rise up %.2f (ped %.2f) down %.2f (ped %.2f)'
                  % ('DC track only', len(vdc), u[0], u[1], d[0], d[1],
                     rise(vdc, zup, True)[0], rise(vdc, zup, True)[1],
                     rise(vdc, zdn, False)[0], rise(vdc, zdn, False)[1]))
        ok = np.isfinite(vf)
        u, d = fit_edge(vf[ok], zup, True), fit_edge(vf[ok], zdn, False)
        print('%-22s %8d   sigma %.3f at %+.2f   sigma %.3f at %+.2f   20-80%% rise up %.2f (ped %.2f) down %.2f (ped %.2f)'
              % (label, ok.sum(), u[0], u[1], d[0], d[1],
                 rise(vf[ok], zup, True)[0], rise(vf[ok], zup, True)[1],
                 rise(vf[ok], zdn, False)[0], rise(vf[ok], zdn, False)[1]))
        rows.append((label, vf[ok]))
    bw = 0.05; bins = np.arange(a.zmin, a.zmax + bw, bw); c = 0.5 * (bins[1:] + bins[:-1])
    fig, ax = plt.subplots(1, 3, figsize=(20, 5.5))
    hd, _ = np.histogram(load(a.sets[0].split('=', 1)[1], a.pid)[0], bins=bins)
    for k, (lo, hi, title) in enumerate([(a.zmin, a.zmax, 'FMT-refit vertex z'),
                                         (zup - 1.5, zup + 1.5, 'upstream wall'),
                                         (zdn - 1.5, zdn + 1.5, 'downstream wall')]):
        ax[k].step(c, hd, where='mid', color='k', lw=1, label='DC')
        for label, v in rows:
            h, _ = np.histogram(v, bins=bins); ax[k].step(c, h, where='mid', label=label)
        ax[k].set_xlim(lo, hi); ax[k].set_xlabel('vz [cm]'); ax[k].set_title(title); ax[k].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(a.out, dpi=100); print('wrote', a.out)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('sets', nargs='+', help='label=file.csv')
    ap.add_argument('-o', '--out', default='vertex_compare.png')
    ap.add_argument('--zmin', type=float, default=-15); ap.add_argument('--zmax', type=float, default=10)
    ap.add_argument('--peak', type=float, default=None, help='z of the peak to fit (default: auto from the FMT histogram)')
    ap.add_argument('--half', type=float, default=1.5, help='half window of the peak fit [cm]')
    ap.add_argument('--pid', type=int, default=11)
    ap.add_argument('--edges', default=None, help='long target: "zUp,zDown" of the cell walls [cm]')
    a = ap.parse_args()
    if a.edges:
        edge_analysis(a); return
    bw = 0.05
    fig, ax = plt.subplots(1, 3, figsize=(20, 5.5))
    results = []
    print('%-22s %8s %8s | %-28s | %-28s' % ('set', 'n_el', 'n_refit', 'DC vz peak: mean, sigma [cm]', 'FMT vz peak: mean, sigma [cm]'))
    for i, spec in enumerate(a.sets):
        label, fn = spec.split('=', 1)
        vdc, vf, nclu, vb = load(fn, a.pid)
        ok = np.isfinite(vf)
        bins = np.arange(a.zmin, a.zmax + bw, bw)
        hd, _ = np.histogram(vdc, bins=bins); hf, _ = np.histogram(vf[ok], bins=bins)
        c = 0.5 * (bins[1:] + bins[:-1])
        if i == 0: ax[0].step(c, hd, where='mid', color='k', label='DC (' + label + ')')
        ax[1].step(c, hf, where='mid', label=label)
        # peak position: sharpest structure of the FMT histogram (max of a 0.3 cm smoothed excess)
        if a.peak is None:
            sm = np.convolve(hf, np.ones(7) / 7, mode='same'); bg = np.convolve(hf, np.ones(61) / 61, mode='same')
            z0 = c[np.argmax(sm - bg)]
        else: z0 = a.peak
        fd = fit_peak(vdc, z0, a.half, bw); ff = fit_peak(vf[ok], z0, a.half, bw)
        sd = '%.3f, %.3f+-%.3f' % (fd[0][1], abs(fd[0][2]), fd[1][2]) if fd else 'fit failed'
        sf = '%.3f, %.3f+-%.3f' % (ff[0][1], abs(ff[0][2]), ff[1][2]) if ff else 'fit failed'
        results.append((label, abs(ff[0][2]) if ff else np.nan, abs(fd[0][2]) if fd else np.nan))
        # The Gaussian core alone can improve while the distribution as a whole gets worse, and the other
        # way round: a set that refits more tracks, or that stops attaching a wrong cluster, moves the
        # tails. The 68 % half-width about the median of the same window is quoted next to it so that
        # the two are read together (docs/METHOD.md, "Disk-1 frame").
        w = vf[ok]; w = w[(w > z0 - 2.5) & (w < z0 + 2.5)]
        hw = np.percentile(np.abs(w - np.median(w)), 68) if len(w) > 100 else np.nan
        print('%-22s %8d %8d | %-28s | %-28s  68%%: %.3f  (peak search z0=%.2f)'
              % (label, len(vdc), ok.sum(), sd, sf, hw, z0))
        if ff:
            x = np.linspace(z0 - a.half, z0 + a.half, 200)
            ax[2].step(c, hf, where='mid', label='%s: sigma=%.3f cm' % (label, abs(ff[0][2])))
            ax[2].plot(x, gaus_lin(x, *ff[0]), lw=1)
            ax[2].set_xlim(z0 - a.half, z0 + a.half)
    ax[0].set_title('DC vertex z (electrons)'); ax[1].set_title('FMT-refit vertex z'); ax[2].set_title('FMT vertex, fitted peak')
    for k in range(3): ax[k].set_xlabel('vz [cm]'); ax[k].legend(fontsize=8)
    if len(results) > 1:
        base = results[0][1]
        print()
        print('FMT vertex sigma relative to the first set (%s = %.3f cm):' % (results[0][0], base))
        for lab, sf_, sd_ in results: print('  %-22s %.3f cm  (%+.1f %%)' % (lab, sf_, 100 * (sf_ - base) / base))
    fig.tight_layout(); fig.savefig(a.out, dpi=100); print('wrote', a.out)

if __name__ == '__main__':
    main()
