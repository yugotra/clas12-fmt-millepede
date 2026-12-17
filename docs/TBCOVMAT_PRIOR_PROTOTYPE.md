# Prototype: DC covariance (`TBCovMat`) as the track prior

Status: **experimental, off by default** (`track.prior = diag`). Branch `prototype/tbcovmat-prior`.

## What it does

The default prior on the four local line parameters (x0, y0 [mm], tx, ty [mrad] at `zRef`) is diagonal:
`track.sigmaXY_mm` and `track.sigmaSlope_mrad`, each with a 1/p term. With `track.prior = cov` the prior is
instead the covariance the DC Kalman fit reports for the track:

1. `TimeBasedTrkg::TBCovMat` holds the covariance of (x, y, z, theta, phi, p) at the vertex, lab frame, in cm,
   rad and GeV (the z row is zero). It is matched to the track by `id` and needs `track.source = tb`.
2. `Swimmer.lineCovariance` swims the vertex state, perturbed in its five free parameters, to the plane
   `z = zRef` with the coatjava swimmer and takes central differences. This gives the 4x5 Jacobian to
   (x0, y0, tx, ty); the prior covariance is `J C J^T`.
3. `LocalFit` uses the inverse covariance for ranking cluster combinations. The Millepede prior is written as
   four whitened unit-sigma zero measurements, the rows of `L^-1` with `C = L L^T`. A track whose covariance is
   missing or not positive definite falls back to the diagonal prior (the summary counts them).

Other keys: `track.cov.scale` (multiplies C), `track.cov.floorXY_mm` and `track.cov.floorSlope_mrad` (added in
quadrature for systematics the Kalman fit does not know). The summary prints the median prior widths, the
x0-tx correlation, and an estimate of the scale the data support: the factor on the covariance for which the
median of r^2 / (sigma_meas^2 + d C d^T) over matched hits is 0.455, the median of chi2 with one degree of freedom.

Checks: the whitened records reproduce `a^T C^-1 a` to 1e-10; `LocalFit` with a correlated prior reproduces the
closed-form one-measurement chi2 to 8 digits.

## What it shows (RG-D, `ctrl_18329-10-14.hipo` torus -, `ctrl_18528-10-14.hipo` torus +)

Config `rgd_fall2023_rigid10mm`, start `rgd_rigid10mm_flipped.txt`, 8 iterations (windows 12,10,8,6,5,4,4,4 mm),
sector nuisance off. The files are small: 20k events, 5.4k (torus -) and 7.2k (torus +) matched hits.

**1. The Kalman covariance is about 2.5 times too wide in position.** At the FMT plane the median prior widths are
sigma(x0) = 4.7 mm, sigma(tx) = 1.3 mrad, correlation -0.95, against 2.0 mm and 1.0 mrad for the diagonal prior.
The residual core against the DC reference is 1.6 to 1.9 mm. The data support the covariance times 0.19
(widths times 0.44); the diagonal prior would need 0.65 (widths times 0.8).

**2. The stack z no longer depends on the prior size.** Fitted dZ of disk 1 (mm, error from pede), torus -:

| prior | dZ1 | | prior | dZ1 |
|---|---|---|---|---|
| diag, sigmas x0.5 | 25.46 +- 0.11 | | cov, scale 0.05 | 26.12 +- 0.05 |
| diag, x1 (default) | 25.63 +- 0.21 | | cov, scale 0.19 | 26.23 +- 0.07 |
| diag, x2 | 25.73 +- 0.42 | | cov, scale 0.5 | 26.23 +- 0.11 |
| diag, x4 | 25.95 +- 0.84 | | cov, scale 1 | 26.14 +- 0.16 |
| | | | cov, scale 2 | 26.10 +- 0.22 |

With the diagonal prior dZ moves 0.5 mm over a factor of 8 in prior width and its error grows with it: the prior is
setting part of z. With the covariance prior dZ moves 0.13 mm over a factor of 40 in covariance, and the error is
smaller at equal calibration (0.07 against about 0.17).

**3. The covariance prior changes the other constants by more than their errors.** Against the default diagonal
prior (torus -): dZ +0.5 to +0.6 mm, layer-1 dY -0.3 mm (error 0.05), layer-1 rotZ +0.3 to +0.5 deg. The
same shifts appear at torus +, so they are polarity-even.

**4. It does not remove the polarity dependence of z.** Torus - minus torus + stack z: 6.62 mm (diag), 6.28 mm (cov,
scale 1), 6.46 mm (cov, scale 0.19). A correlated prior is not what makes the two polarities disagree.

**5. DC-referenced held-out residuals cannot tell the tables apart.** Training on the first 10,000 events and
evaluating on the rest, the residual widths of the diagonal- and covariance-prior tables agree within about 0.03 mm
per layer, and both beat the starting table in layer 1. A 0.3 mm shift of a layer offset is hidden in a 1.7 mm width.

## What it does not show

* Which set of constants is closer to the truth. Item 3 says the prior matters; nothing here says which is right.
  The residual test in item 5 uses the same DC reference, and the scale calibration uses the fitted data.
* Anything with the DC-sector nuisance terms on, or on RG-E, or on full-statistics samples.
* The covariance is the DC Kalman covariance transported to the vertex. It does not contain DC alignment, field-map or
  calibration systematics, which are probably what dominate the 1.8 mm residual core. The calibrated scale absorbs
  their size but not their correlation structure.
* The `rec` track source has no covariance bank, so this works only with `track.source = tb` (or `auto` on files that
  carry `TBTracks`).

## What would settle it

1. A toy with correlated (x0, tx) track errors of known size, to see which prior recovers injected constants without bias.
2. The FMT-refit vertex comparison (`fmt_refit_vertex.groovy`, `vertex_compare.py`) with tables fitted using each prior,
   on events not used for the fit.
3. Full-statistics samples of both polarities, with the sector nuisance terms on and off.
4. A floor for the unmodelled DC systematics, fitted instead of folded into one scale.

Until then the diagonal prior stays the default.
