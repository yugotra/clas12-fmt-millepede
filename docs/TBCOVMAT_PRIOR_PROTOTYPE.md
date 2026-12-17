# Prototype: DC covariance (`TBCovMat`) as the track prior

Status: **experimental, off by default** (`track.prior = diag`). Branch `prototype/tbcovmat-prior`.

## What it does

The default prior on the four local line parameters (x0, y0 [mm], tx, ty [mrad] at `zRef`) is diagonal:
`track.sigmaXY_mm` and `track.sigmaSlope_mrad`, each with a 1/p term. With `track.prior = cov` the prior is
instead the covariance the DC Kalman fit reports for the track:

1. `TimeBasedTrkg::TBCovMat` holds the covariance of (x, y, z, theta, phi, p) at the vertex, lab frame, in cm,
   rad and GeV. The z row is not zero: coatjava builds the covariance in the 25 degree tilted sector frame, where
   the vertex lies in the plane z_t = 0, and rotates it, so var(z) = tan^2(25) var(x) in sector 1 (measured:
   0.21744 = tan^2(25), 7,113 of 7,113 tracks have C33 != 0) and the matrix has rank five. The bank is matched to
   the track by `id` (source `tb`); `REC::CovMat` (upper triangle, matched by `pindex`) is read for source `rec`
   and gives identical results on the two control files.
2. `Swimmer.lineCovariance` swims the vertex state, perturbed in all six parameters (x, y, z, theta, phi, p), to
   the plane `z = zRef` with the coatjava swimmer and takes central differences. This gives the 4x6 Jacobian to
   (x0, y0, tx, ty); the prior covariance is `J C J^T` with the full 6x6 matrix.
3. `LocalFit` uses the inverse covariance for ranking cluster combinations. The Millepede prior is written as
   four whitened unit-sigma zero measurements, the rows of `L^-1` with `C = L L^T`. A track whose covariance is
   missing or not positive definite falls back to the diagonal prior (the summary counts them).

Other keys: `track.cov.matchPrior` (`diag` by default: the cluster-combination search, the ambiguity cut and the chi2
cut use the diagonal prior, so the hit sample is the same as without the covariance prior; `cov` uses the covariance
there too), `track.cov.scale` (multiplies C), `track.cov.floorXY_mm` and `track.cov.floorSlope_mrad` (added in
quadrature for systematics the Kalman fit does not know)), `match.secondPass` (off by default: acceptance and derivatives on the fitted line, see "Second pass"). The summary prints the median prior widths, the
x0-tx correlation, and an estimate of the scale the data support: the factor on the covariance for which the
median of r^2 / (sigma_meas^2 + d C d^T) over matched hits is 0.455, the median of chi2 with one degree of freedom.

Checks: the whitened records reproduce `a^T C^-1 a` to 1e-10; `LocalFit` with a correlated prior reproduces the
closed-form one-measurement chi2 to 8 digits.

## Update after review (six-parameter Jacobian, selection, REC::CovMat)

The numbers in "What it shows" below were taken with the first version, which dropped the vertex z row and
matched hits with the covariance prior. Re-run (same files, config, windows; 8 iterations), disk-1 constants and
matched hits in layers 1, 2, 3:

| torus | prior | matching | dZ1 [mm] | dY1 [mm] | rotZ1 [deg] | matched L1/L2/L3 |
|---|---|---|---|---|---|---|
| - | diag | diag | 25.629 +- 0.214 | -4.014 | 178.880 | 367 / 2497 / 2510 |
| - | cov x1 | cov | 26.132 +- 0.172 | -4.304 | 179.275 | 369 / 2501 / 2515 |
| - | cov x1 | diag | 26.162 +- 0.172 | -4.297 | 179.282 | 366 / 2485 / 2498 |
| - | cov x0.19 | cov | 26.202 +- 0.082 | -4.315 | 179.209 | 371 / 2635 / 2646 |
| - | cov x0.19 | diag | 26.220 +- 0.083 | -4.311 | 179.244 | 367 / 2487 / 2499 |
| + | diag | diag | 19.005 +- 0.207 | -3.783 | 178.162 | 461 / 3384 / 3403 |
| + | cov x1 | cov | 19.689 +- 0.168 | -4.141 | 178.764 | 452 / 3397 / 3419 |
| + | cov x1 | diag | 19.718 +- 0.168 | -4.141 | 178.763 | 449 / 3393 / 3411 |
| + | cov x0.19 | cov | 19.620 +- 0.079 | -4.132 | 178.673 | 461 / 3602 / 3625 |
| + | cov x0.19 | diag | 19.565 +- 0.081 | -4.137 | 178.673 | 453 / 3404 / 3425 |

* **The z row.** Including it changes the per-track prior by little: sigma(x0) by +0.3 % at the median, +8.7 % at the
  84th and +13 % at the 95th percentile (sigma(y0) and the slopes by under 2 %; 1,062 tracks above 3 GeV, torus -).
  The review estimated 15 to 40 % of the radial variance; that is not what the bank gives. The medians of the
  summary did not move (4.75 mm and 1.31 mrad, correlation -0.95).
* **Selection.** The prior changes which hits are matched only slightly when the combination search uses the
  covariance (+6 % matched hits in layers 2 and 3 at scale 0.19, +0.1 to 0.6 % at scale 1, against matching with
  the diagonal prior). Matching with the diagonal prior and fitting with the covariance changes dZ1 by at most
  0.06 mm, dY1 by 0.01 mm and rotZ1 by 0.04 deg against matching with the covariance. The shifts against the diagonal prior survive with the hit sample
  held fixed: dZ1 +0.53 / +0.71 mm, dY1 -0.28 / -0.36 mm, rotZ1 +0.40 / +0.60 deg (torus - / +). So the shifts are
  not a selection effect.
* **Polarity gap** (torus - minus torus +, dZ1): diagonal 6.62 mm; covariance 6.44 (x1) and 6.58 to 6.66 (x0.19)
  mm. The first version gave 6.28 and 6.46. The covariance prior still does not close the gap.
* **Scale suggestion.** The calibration multiplies the covariance as used, floors included; the summary now prints
  the scale and, if floors are set, the floors, so that the suggested keys reproduce the calibrated prior.
* **REC::CovMat.** On both control files `track.source = rec` with `track.prior = cov` gives the same prior
  statistics and matched counts as `tb` (3,317 tracks, 7,205 hits, median sigma(x0) 4.77 mm).

## What it shows (RG-D, `ctrl_18329-10-14.hipo` torus -, `ctrl_18528-10-14.hipo` torus +; first version, see the update above)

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

## Correlated-error toy

`scripts/toy_corr_study.py` runs the toy with reference-track errors drawn from a covariance with corr(x0, tx) = -0.95
(core widths 2.1 mm and 0.57 mrad times a per-track lognormal factor of width 0.3; claimed median sigma(x0) 4.8 mm,
sigma(tx) 1.3 mrad, as in the data). One rigid stack (equal dZ), injected dZ = 1.5 mm, sector nuisance off, 20,000
events, 4 iterations, 20 seeds. Every prior sees the same events for a given seed. Bias is fit minus truth, mean over
20 seeds, with the seed-to-seed scatter; the claimed covariance is 2.3 times too wide in "wide" (the data situation)
and exact in "exact".

dZ bias +- scatter [pede error], mm:

| prior | exact | wide | wide, radial bias +0.5 mm | wide, radial bias -0.5 mm | wide, 10 % tracks 3x worse |
|---|---|---|---|---|---|
| diag x0.5 | +0.036+-0.068 [0.014] | same | -1.207+-0.070 | +1.277+-0.064 | +0.029+-0.081 |
| diag x1 | +0.041+-0.049 [0.025] | same | -1.205+-0.051 | +1.285+-0.047 | +0.043+-0.049 |
| diag x2 | +0.050+-0.044 [0.049] | same | -1.196+-0.044 | +1.295+-0.045 | +0.059+-0.048 |
| diag x4 | +0.056+-0.044 [0.098] | same | -1.191+-0.044 | +1.302+-0.044 | +0.068+-0.051 |
| cov x0.19 | +0.031+-0.047 [0.017] | +0.033+-0.040 [0.039] | -1.211+-0.040 | +1.278+-0.040 | +0.039+-0.045 |
| cov x1 | +0.033+-0.040 [0.039] | +0.034+-0.038 [0.090] | -1.211+-0.038 | +1.278+-0.039 | +0.045+-0.053 |
| cov x2 | +0.034+-0.038 [0.055] | +0.034+-0.040 [0.127] | -1.211+-0.040 | +1.278+-0.041 | +0.047+-0.057 |

(The diagonal prior does not use the claim, so its "exact" and "wide" rows are the same runs. dX, dY and rotZ are
unbiased within 0.01 mm / 0.01 deg for every prior and are not tabulated. cov x0.05 is also in the sweep.)

What it shows:

1. **With zero-mean correlated errors every prior is nearly unbiased.** The residual dZ bias is +0.03 to +0.07 mm,
   about 3 to 7 standard errors of the 20-seed mean but only 2 to 5 % of the 1.5 mm shift. The diagonal prior's bias
   grows with its size (+0.036 to +0.056 mm over a factor 8); the covariance prior's is flat (+0.031 to +0.034 mm).
   Cause of this bias (20 seeds, diag x1 / cov x1, exact claim): it does not come from the strip quantisation
   (+0.040 / +0.031 mm without it), the noise clusters (+0.052 / +0.037), or the 95 % efficiency (+0.036 / +0.032), and
   it persists with all three removed (+0.032 / +0.032 mm, +-0.013 / +-0.009 on the mean). It is not unconverged
   iterations either: the result is identical after 2, 4, 8 and 12 iterations. It stays at 2 to 5 % of the injected
   shift, 15 times smaller than the 0.5 to 0.7 mm shifts between the priors on data.

   Follow-up scan (exact claim, diag x1 / cov x1, `--truth`, `--seed0`). With every true offset zero the bias is
   +0.035 / +0.029 mm on seeds 1 to 20 and +0.043 +-0.006 / +0.041 +-0.006 mm on 40 independent seeds (about 7 sigma), so
   it is real, and it is the same for both priors. It is unchanged when dX, dY and rotZ are also zero (+0.043 / +0.040
   with only dZ = 1.5 mm). Against the injected dZ it is even: +0.037 / +0.030 / +0.041 mm (diag) at -1.5 / 0 / +1.5 and
   +0.065 at +3, paired per seed against dZ = 0: +0.007 +-0.007 at -1.5 and +0.034 +-0.015 at +3 (cov: +0.011 +-0.008,
   +0.036 +-0.011). A term of about +0.009 mm at +-1.5 mm that grows as dZ squared predicts +0.036 at +3, which is what is
   seen, but the paired errors are no smaller than the unpaired ones, so this is a consistent reading and not a
   measurement. The five scan configurations share seeds 1 to 20 and are not independent of each other. In rigid-stack
   mode the three dZ are one parameter, so there is no separate L1 bias.

   **It is not a mismatch of the hit model.** (This replaces an earlier reading in this note.) A noise-free toy with
   nothing injected and no error on the reference track (strip sigma 0, no quantisation, no noise clusters, efficiency 1,
   `toy.sigmaTrack*` and `toy.sigmaSlope*` 0) gives residuals of exactly 0.0 on all 12,917 hits, over the whole range of
   slopes, so the geometry and the hit generation agree. With the correlated reference-track errors on, and still noise
   free and nothing injected, the dZ bias is +0.044 +-0.010 / +0.034 +-0.007 mm (diag / cov, 30 fresh seeds), and it falls
   with the size of those errors: +0.014 +-0.005 / +0.010 +-0.004 at half the error, +0.005 +-0.003 / +0.003 +-0.002 at a
   quarter (the claimed covariance is scaled with the truth for cov; the diagonal prior is not). A constant bias would
   stay at 0.04. Including a run at twice the error (+0.117 +-0.022 / +0.112 +-0.018), the bias goes up by a factor of
   2.7 to 3.3 per doubling of the error over four doublings, that is as the error to the power 1.5 to 1.7: between
   linear and squared, nearer squared. It is a second-order effect of the reference-track error (the fit linearises the
   hit prediction around the reference line, which is off by about 5 mm and 2 mrad), not a hit-model mismatch.

   One specific explanation was tested and does not hold as the main cause. The global derivatives are computed on the
   reference line (`Aligner.java`, `m.dg`), so the slope error multiplies the position error, and with a correlation
   rho between them the product averages to rho sigma_x sigma_t, not zero, which would vanish at rho = 0. Noise-free,
   nothing injected, same widths, 30 seeds (diag / cov): rho = -0.95 gives +0.044 +-0.010 / +0.034 +-0.007 mm, rho = -0.5
   gives +0.036 +-0.010 / +0.028 +-0.007, and rho = 0 gives +0.027 +-0.009 / +0.021 +-0.007. The bias falls with |rho|
   in the predicted direction but is still about 60 % of its size at rho = 0 (3 sigma from zero), so a correlation term
   is at most part of it. The mechanism is not isolated, and the prior comparison is unaffected because both priors
   share the bias.

   **Derivatives on the true line (experiment).** `toy.derivLine=ref|true|mid` makes the toy hand the aligner a second
   set of states (`Track.derivStates`, toy only) from which the local and global derivatives are taken, while the
   prediction and the residual still come from the reference line: `true` is the true line and `mid` the average of the
   two. Same 30 fresh seeds, noise free, nothing injected, rho = -0.95 (diag / cov): `ref` (the normal behaviour,
   reproduces the numbers above exactly) +0.0435 +-0.0095 / +0.0343 +-0.0076 mm, `mid` +0.0348 / +0.0279, `true` +0.0267
   +-0.0093 / +0.0214 +-0.0075. Per seed the shift ref - true is +0.0168 +-0.0009 / +0.0129 +-0.0001 mm, and ref - mid is
   exactly half of it, so the effect of the derivative line is real, linear and sharply measured: it explains about 38 %
   of the bias, and the part that depends on rho. What is left with true-line derivatives, +0.027 +-0.009 / +0.021
   +-0.008 mm (about 3 sigma), is the same as the rho = 0 result with reference-line derivatives, does not change
   between `mid` and `true`, and is the same for both priors. It is therefore not the derivative line, not the
   correlation and not a hit-model mismatch (noise-free residuals are exactly zero). It is real: on 60 further
   seeds (51 to 110, same options, no overlap with the 30 above) the true-line value is +0.0341 +-0.0064 mm (diag, 5.4
   sigma) and +0.0283 +-0.0050 mm (cov, 5.7 sigma), against +0.0492 +-0.0063 and +0.0411 +-0.0050 for the reference line
   on the same seeds (ref - true, paired: +0.0151 +-0.0005 and +0.0129 +-0.0001). The derivative line therefore accounts
   for about 31 % of the bias on these seeds and 38 % on the first 30, and about two thirds remain.

   **The remainder is the acceptance cut at the disk edges, decided on the reference line.** The aligner keeps a
   predicted hit only if the reference line puts it between `match.rMin_cm` (beam hole + 2 mm) and `match.rMax_cm`
   (outer radius - 2 mm) and inside `match.xMargin_cm` of the half-plane boundary, while the toy makes a hit only where
   the true line is inside the disk. With reference errors of about 2 mm against margins of 2 mm, the sign of the radial
   error decides what survives near an edge, the selected sample is lopsided in the radial shift, and a common dZ is a
   radial shift proportional to tan(theta). Two tests, same options as above (noise free, nothing injected, true-line
   derivatives, seeds 51 to 110, diag / cov): with the reference-line cuts off (`match.rMin_cm=0`, `match.rMax_cm=1000`,
   `match.xMargin_cm=1000`) the bias is +0.0067 +-0.0063 / +0.0068 +-0.0050 mm (1.1 and 1.4 sigma from zero), a paired
   change of -0.0274 +-0.0010 / -0.0215 +-0.0008 from the default cuts; and with theta restricted to 14 to 24 degrees,
   so that no track comes within 15 mm of an edge (Rmin 4.26 cm, Rmax 18.48 cm, vertex z within 5 cm), and the default
   cuts, it is +0.0067 +-0.0070 / +0.0080 +-0.0064 mm. Both agree and neither is distinguishable from zero. For the
   diagonal prior the budget on these seeds is +0.049 mm with reference-line derivatives and default cuts, minus 0.015
   for the derivative line and 0.027 for the edge cuts, leaving +0.007 +-0.006 (cov: +0.041, -0.013, -0.022, +0.007
   +-0.005); the two corrections were measured separately with the other left as it was, so their sum is not a
   measurement of the combined case.

   **How many data tracks are near an edge.** Every summary now lists the predicted hits by signed distance to the nearer
   radial acceptance edge (rMin 4.46 cm, rMax 18.28 cm), before the cut (`edgeHist` in `Aligner`). One iteration on the
   RG-D control files (`ctrl_18329-10-14.hipo` torus -, 17,708 predicted hits in the three layers; `ctrl_18528-10-14.hipo`
   torus +, 35,385) and on the correlated toy (rho = -0.95, 20,000 events, 60,000 predicted hits):

   - within 2 mm of an edge: 6.1 % (torus -), 14.0 % (torus +), 4.1 % (toy);
   - within 4 mm of an edge: 12.0 %, 27.1 %, 8.2 % (per layer 10.8 to 13.2 %, 26.7 to 27.3 %, 7.9 to 8.3 %);
   - rejected by the radial cut: 14.5 %, 29.2 %, 12.3 %.

   So in the data a larger share of tracks sits within the reference error of an edge than in the toy, and about three
   times larger for torus +. The calibrated reference error on data is about 2 mm in the local coordinate (median
   sigma(x0) 4.75 mm times the square root of the calibration hint 0.18), the same as the toy's 2.1 mm.

   **Inner and outer edge, and the sign on data.** The summary now splits the counts by the edge a hit is nearer to.
   Within 4 mm of the inner edge (rMin): 11.8 % (torus -), 26.8 % (torus +), 5.4 % (toy); within 4 mm of the outer edge
   (rMax): 0.23 %, 0.22 %, 2.8 %. In the data the effect is the inner edge: the tracks sit at small radius, and almost none
   reaches the outer edge, which the toy does through its theta up to 32 degrees. In the toy the two cuts push dZ in
   opposite directions (noise free, nothing injected, true-line derivatives, seeds 51 to 110, paired changes when one cut
   is switched off, diag / cov): without the inner cut the bias rises by +0.0313 +-0.0008 / +0.0264 +-0.0003 mm, so the
   inner cut pulls dZ down by that much; without the outer cut it falls by 0.0596 +-0.0010 / 0.0475 +-0.0008 mm, so the outer
   cut pulls dZ up. The two add up to the +0.027 / +0.022 mm of the all-cuts-off test (+0.028 / +0.021 from the sum). The
   outer edge is 3.7 times more effective per track (+2.1 against -0.58 micrometres per percent of tracks within 4 mm,
   diag), as expected for its larger lever arm (the dZ response goes with tan(theta), and the outer edge is at the larger
   radius). The sign is consistent with the picture that the kept sample near an edge has reference errors biased
   towards the inside: true hits are then displaced outward near the outer edge and inward near the inner edge.

   Scaling the toy per-percent effects to the data shares, and correcting the lever arm by the ratio of the mean
   r squared of the matched hits (132.6 cm^2 in the toy, 60.8 torus -, 51.0 torus +; factor 2.2 and 2.6), gives a dZ
   bias from the edge cuts of about -0.06 to -0.14 mm for torus - and -0.15 to -0.39 mm for torus + (diag; cov
   -0.05 to -0.12 and -0.13 to -0.33), in each pair without and with the lever-arm correction. The sign is negative in
   both polarities because the data are inner-edge dominated, and larger for torus +. The polarity gap dZ1(torus -) -
   dZ1(torus +) of 6.4 to 6.6 mm would be overstated by about 0.09 to 0.25 mm (1.4 to 4 %), and the difference between
   diag and cov in this effect is 0.02 mm (torus -) to 0.06 mm (torus +), the same sign as the observed cov - diag shifts of
   +0.53 and +0.71 mm and 4 to 9 % of them. This is a scaling argument and not a measurement on data: it takes the
   toy's response per percent of tracks near an edge, a reference error of about 2 mm and a rigid stack, and the effect
   grows faster than linearly with the reference error (sigma to the power 1.5 to 1.7), so a data reference error 20 %
   larger would give about 30 % more. The usual remedy, deciding the acceptance on the line fitted through the FMT hits
   (a second pass, as for the derivatives), is implemented as `match.secondPass` (section "Second pass" below).

   **It is not the cuts or the down-weighting.** `config/toy.properties` switches on `pede.chisqcut 30 6` and
   `outlierdownweighting 3` (off by default in pede), and the matching uses `match.maxChi2ndf` 15, a 10 mm window and the
   diagonal prior for its chi2. With true-line derivatives, noise free, nothing injected, 30 fresh seeds, one track per
   event (diag / cov), every one of these switched off (`pede.chisqcut=none`, `pede.outlierdownweighting=none`,
   `match.maxChi2ndf=1e9`, `match.window_mm=200`, `track.cov.matchPrior=cov`) gives +0.037 +-0.010 / +0.024 +-0.008 mm, a
   paired change of +0.010 +-0.006 / +0.002 +-0.002 from the baseline above; the pede cuts alone off give +0.031 /
   +0.021 (paired change +0.004 +-0.005 / -0.000 +-0.002) and the matching alone off +0.026 / +0.023 (paired change
   -0.000 +-0.002 / +0.002 +-0.001). So the remainder does not come from selecting or down-weighting tracks by their
   reference error. Nor does it come from the second-order error of the local residual model: with derivatives on the
   mid line, which cancels that term, the bias is exactly the average of the reference-line and true-line values, no
   better. The runs share seeds 21 to 50 and are not independent of each other. On data the corresponding effect (the
   derivatives are taken on the DC reference line) exists whenever the reference errors are large and correlated,
   as with TBCovMat; the toy size is 0.03 to 0.04 mm in dZ, small against the 0.5 to 0.7 mm differences between
   priors. The usual remedy, recomputing the derivatives on the line fitted through the FMT hits, is implemented as
   `match.secondPass` (section "Second pass" below).
2. **The covariance prior has a smaller scatter** (0.038 to 0.047 mm against 0.044 to 0.068 mm for the diagonal prior)
   and its scatter does not depend on its scale for scale >= 0.19. That reproduces the qualitative behaviour on data
   (z insensitive to prior size under the covariance prior).
3. **pede's error follows the prior, not the data.** The diagonal prior's error grows 0.014 to 0.098 mm over a factor 8
   while the scatter stays near 0.045 mm; the covariance prior at the wrong scale (x1 on a claim 2.3 times too wide)
   reports 0.090 mm for a true scatter of 0.038 mm. The data sweep (0.108 to 0.838 mm) has the same shape, so the
   quoted errors there are set by the prior as well.
4. **The calibration recovers the claim inflation.** The summary's suggested scale is 0.99 for the exact claim and 0.19
   for the 2.3 times wide claim (true 0.19), so the 0.19 found on data is a measurement of the data's mismatch, within
   this toy's one noise cluster per layer.
5. **A coherent radial shift of the reference track is not removed by any prior.** A 0.5 mm radial shift moves the stack
   z by -1.21 mm (+1.28 mm for the opposite sign), the same for the diagonal and the covariance prior and for every
   prior size. The constants take their z information from the prior, so a bias in the prior's centre passes through
   whatever its width or correlation. This matches the data result that the polarity gap of 6.3 to 6.6 mm stays under
   both priors.
6. **Heavy tails do not explain the data's prior-size slide.** With 10 % of tracks three times worse than claimed the
   slide over the diagonal sweep is 0.04 mm, against 0.5 mm in the RG-D torus - data. The slide therefore needs
   something the toy lacks (real background, selection, population-dependent biases).
7. **A prior far too tight fails.** cov x0.05 on an exact claim (prior 4.5 times too narrow) makes pede reject more than
   a third of the data in iteration 2, in all 20 seeds, and no result is produced. One more run failed in iteration 1
   (tails, cov x0.5, seed 18); it is left out of that row's statistics.

Caveats: the toy has one noise cluster per layer, Gaussian strips, independent x and y errors, an error model with the
same correlation for every track, and a bias that is the same for every track. It tests the estimator, not the DC.

## Vertex-covariance toy (end-to-end test of the transport)

The earlier toys hand the aligner a covariance of the line parameters at the FMT plane directly, so they never
exercised `Swimmer.lineCovariance`, the transport from the DC vertex covariance (x, y, z, theta, phi, p) to
(x0, y0, tx, ty) with its z column. `toy.vcov.enable=true` (needs coatjava and its field maps; `toy.torus` and
`toy.solenoid` are required and set the field scales, -1 and -1 in every run below) does. Tracks are drawn at a true vertex state and swum to the plane with the coatjava
swimmer; the reference track is the swim of the vertex state perturbed by errors drawn in the 25 degree tilted sector
frame (sigma 6 mm, 6 mm, 0.6 mrad, 9.7 mrad, 0.6 % in p, so the lab matrix has rank five and var(z) = sin^2(25)
var(x_t)); the track carries that lab covariance as `cov6`, as TBCovMat does. `toy.vcov.trueScale` multiplies the true
errors to make the claim too wide.

1. **Monte Carlo check of `lineCovariance`** (`tests/vcov_toy/run_check.sh`, opt-in, about 20 s): 48 cases, namely
   12 tracks (all six sectors, theta 10 to 32 degrees, p 2.5 to 7 GeV, both charges) in each of the four combinations of
   solenoid and torus sign, 20,000 vertex draws each in the tilted five-parameter frame, swum with the coatjava
   swimmer. Every element of the 4x4 line covariance is compared with the sample covariance: the variances agree to 3.3 %
   at worst, the off-diagonal elements (normalised) to 0.030, and the mean whitened chi2 of the deviations from the
   nominal swim is within 0.052 of 4. The negative control, the same transport with the z row and column of the vertex
   covariance dropped (what the first prototype did), is seen in all 48 cases (deviation 0.104 to 0.415). The torus sign
   does not change the swim at the FMT plane, so the field combinations mainly test the solenoid sign; there is no
   multiple scattering in this check. It tests the algebra and units of the transport against the swimmer. That
   TBCovMat has the (x, y, z, theta, phi, p) layout assumed is a separate fact, taken from the coatjava source
   (Track.java, jm to jt to js) and from the data (C33 / C11 = tan^2 25 degrees on 7,113 of 7,113 tracks, and
   `REC::CovMat` equal to `TBCovMat`); the order of theta, phi and p was not checked against the data.
2. **Consistency of the toy itself**: the mean chi2 of (reference - true) against the derived line covariance is 4.011
   for four parameters, and e^2/var is 1.00 to 1.01 in each of x0, y0, tx, ty (20,000 tracks).
3. **Through the aligner** (one seed of 20,000 events, no noise clusters, matching window 40 mm, injected dX 0.8,
   dY -0.5, dZ 1.5 mm, rotZ 0.30 / -0.40 / 0.15 degrees, sector nuisance terms off, 4 iterations, cov x1):
   with `track.cov.matchPrior=cov` the constants come back as dX 0.80, dY -0.50, dZ 1.55 mm and rotZ 0.33 / -0.38 /
   0.17, and the calibrator suggests 0.97 for the exact claim and 0.158 with the true errors scaled by 0.4 (expected
   0.16). The transport, the units and the calibrator are therefore consistent.
4. **A finding about the matching prior.** With the default `track.cov.matchPrior=diag` the same run uses 9,645 tracks
   instead of 17,010, suggests 0.47 for the exact claim, and returns dZ 0.75 mm for the injected 1.5. The diagonal
   prior is 1.2 mm wide in x0 against true errors of 6 mm, so its chi2 cut removes the tracks with large errors and
   the surviving sample is too good: the calibration is biased low and the constants are biased. The diagonal prior
   as the fit prior with the same truth stops in pede (no result in iteration 2). The effect needs true errors well
   above the diagonal prior. On the RG-D data it is absent: matching with the covariance changes dZ1 by 0.03 mm
   (26.132 against 26.162) and leaves the calibration hint at 0.18, so the 0.18 reported above is not a
   truncation artefact and the data errors really are smaller than TBCovMat claims. A calibration run on a new
   data set should still use `matchPrior=cov`, which removes the question.

Not covered: noise clusters and the default window in this mode, more than one seed, and a field map that differs
from the one the reconstruction used.

## FMT-refit vertex comparison (held-out events)

Tables were fitted on the first 10,000 events of each control file (`-b 10000`, 8 iterations, windows 12,10,8,6,5,4,4,4,
sector nuisance off, matching with the diagonal prior): diag; cov x1; cov x0.19. Every table was then used in
`fmt_refit_vertex.groovy -skip 10000` (events 10,001 to 20,113, never seen by the fits) with the pinned July-2026
CCDB, the historical symmetric maps and no field shifts, and compared with `scripts/vertex_paired.py` on the electrons
(common sample: refit present with |vz_fmt - vz_dc| < 5 cm in the compared sets, not CCDB). Three numbers per table:
the median of vz_fmt - vz_dc (the offset of the whole distribution; the only one that sees a z shift of the alignment),
the 68 % half-width of vz_fmt - vz_dc (shift-blind; contains the DC vertex error) and the median FMT-refit chi2 (no
discrimination: 0.03 to 0.07 for every fitted table). The differences are full-sample values; their errors are paired
bootstrap spreads (300 resamples). Everything is relative to the DC vertex, whose own bias is part of the offset.

Same polarity (1,271 torus - and 3,126 torus + electrons in the common sample):

| events | table | median dvz [cm] | vs diag [cm] | half-width [cm] | vs diag [cm] |
|---|---|---|---|---|---|
| torus - | CCDB (1,205) | -0.964 | -0.8272 +- 0.0343 | 0.972 | +0.4396 +- 0.0282 |
| torus - | starting table | -0.087 | +0.0496 +- 0.0173 | 0.659 | +0.1264 +- 0.0168 |
| torus - | diag | -0.137 |  | 0.533 |  |
| torus - | cov x1 | -0.107 | +0.0297 +- 0.0089 | 0.513 | -0.0194 +- 0.0110 |
| torus - | cov x0.19 | -0.118 | +0.0183 +- 0.0106 | 0.521 | -0.0118 +- 0.0101 |
| torus + | CCDB (2,919) | -0.163 | -0.3150 +- 0.0250 | 1.201 | +0.2905 +- 0.0224 |
| torus + | starting table | +0.758 | +0.6065 +- 0.0110 | 0.969 | +0.0584 +- 0.0132 |
| torus + | diag | +0.152 |  | 0.910 |  |
| torus + | cov x1 | +0.175 | +0.0240 +- 0.0090 | 0.907 | -0.0035 +- 0.0085 |
| torus + | cov x0.19 | +0.177 | +0.0257 +- 0.0088 | 0.904 | -0.0068 +- 0.0110 |

Transfer (tables trained on one polarity, applied to the other; 3,113 torus + and 1,258 torus - electrons; reference = diag
trained on the other polarity):

| events | table | median dvz [cm] | vs ref [cm] | half-width [cm] | vs ref [cm] |
|---|---|---|---|---|---|
| torus + | diag trained - | +0.724 |  | 0.948 |  |
| torus + | cov x1 trained - | +0.753 | +0.0289 +- 0.0090 | 0.943 | -0.0055 +- 0.0088 |
| torus + | cov x0.19 trained - | +0.748 | +0.0235 +- 0.0094 | 0.953 | +0.0044 +- 0.0096 |
| torus + | starting table | +0.757 | +0.0327 +- 0.0143 | 0.957 | +0.0084 +- 0.0154 |
| torus + | diag trained + (same polarity) | +0.150 | -0.5741 +- 0.0134 | 0.903 | -0.0448 +- 0.0115 |
| torus - | diag trained + | -0.732 |  | 0.615 |  |
| torus - | cov x1 trained + | -0.700 | +0.0324 +- 0.0102 | 0.579 | -0.0352 +- 0.0119 |
| torus - | cov x0.19 trained + | -0.701 | +0.0314 +- 0.0098 | 0.578 | -0.0370 +- 0.0118 |
| torus - | starting table | -0.084 | +0.6481 +- 0.0152 | 0.647 | +0.0327 +- 0.0156 |
| torus - | diag trained - (same polarity) | -0.135 | +0.5971 +- 0.0130 | 0.528 | -0.0871 +- 0.0146 |

Swapping only dZ (cov dZ into the diag table, "dZ only"; diag dZ into the cov table, "non-z only"), refitted on the same
held-out events, shift of the median vz_fmt - vz_dc relative to the diag table [mm]:

| events | cov table | dZ cov - diag [mm] | dZ only [mm] | ratio | non-z only [mm] | full cov table [mm] |
|---|---|---|---|---|---|---|
| torus - | cov x1 | +0.560 | +0.473 +- 0.043 | 0.84 | -0.275 +- 0.094 | +0.273 +- 0.094 |
| torus - | cov x0.19 | +0.602 | +0.496 +- 0.046 | 0.82 | -0.346 +- 0.104 | +0.175 +- 0.105 |
| torus + | cov x1 | +0.610 | +0.556 +- 0.038 | 0.91 | -0.302 +- 0.089 | +0.236 +- 0.082 |
| torus + | cov x0.19 | +0.348 | +0.335 +- 0.020 | 0.96 | -0.024 +- 0.088 | +0.300 +- 0.089 |

What it shows:

1. **The priors differ by a polarity-even shift of the FMT vertex of +0.018 to +0.032 cm (0.2 to 0.3 mm).** The covariance
   tables move the median vz_fmt - vz_dc up in all eight comparisons, by 1.7 to 3.3 sigma each, in both polarities and in
   both transfers. The first version of this check, which looked only at the width and chi2, could not see it.
2. **The vertex follows a dZ change one to one; the shift between the priors is small because the other constants cancel
   half of it.** A dZ-only swap moves the vertex by 0.82 to 0.96 of the dZ change, the same ratio (about 0.9) as the 6 mm
   polarity gap gives across polarities (0.57 to 0.60 cm). The cov tables' other constants (dY about -0.3 mm, dX, rotZ
   +0.4 to 0.6 deg) pull the vertex back by 0.28 to 0.35 mm in three of four cases (about 0 in the fourth), so the net shift
   is 0.18 to 0.30 mm. The earlier statement that the vertex follows dZ by about 0.4 mixed the two effects and is withdrawn.
3. **Whether the shift is an improvement cannot be told from the offset.** The offsets relative to DC are of opposite sign in
   the two polarities (-0.137 cm at torus -, +0.152 cm at torus + for diag), so a common upward shift moves one toward zero
   and the other away. Nothing here says that zero is the right answer, since the DC vertex has its own polarity-odd bias.
4. **The polarity-odd part is untouched.** A table trained on the other polarity moves the offset by 0.57 to 0.60 cm
   (the 6 mm stack-z polarity gap) for diag and for both cov tables alike. The covariance prior does not reduce it.
5. **The width.** Same-polarity cov tables are 0.004 to 0.019 cm narrower than diag (0.7 to 4 %, within 1.8 sigma); in the
   transfer from torus - to torus + they are equal to diag, in the reverse transfer 0.035 cm (6 %) narrower (about 3
   sigma). Tables trained on the other polarity gain at most 0.014 cm in width over the starting table on torus + events and
   0.03 (diag) to 0.07 (cov) cm on torus - events, against 0.06 to 0.15 cm for same-polarity tables.
6. **The common sample.** Choosing it without the CCDB table raises the counts from 1,205 to 1,271 (torus -) and from 2,919 to
   3,126 (torus +); the diag-versus-cov differences moved by less than one bootstrap sigma compared with the sample that
   includes CCDB.
7. **The target walls cannot answer it.** With the same tables, the paired wall-position difference cov minus diag is
   -0.07 to +0.14 cm with bootstrap errors of 0.06 to 0.26 cm (torus +: +0.12 +- 0.07 and +0.14 +- 0.12 cm; torus -:
   -0.07 +- 0.26 and +0.09 +- 0.16 cm), the same sign as the median shift but 3 to 10 times noisier. The Gaussian
   widths of the wall fits are likewise inside their errors. An absolute answer needs full-statistics files.

## Second pass: acceptance and derivatives on the fitted line

`match.secondPass=true` (off by default; needs `track.nLocal = 4`; `match.pass1Relax_mm`, default 20, sets the widening)
removes the two effects found above, which both come from using the DC reference line where the FMT-fitted line is
better.

1. **Pass 1** is the existing matching and local fit, with the radial acceptance (`match.rMin_cm`, `match.rMax_cm`) and
   the half-plane margin (`match.xMargin_cm`) widened by `match.pass1Relax_mm`, so that the reference error no longer
   decides which hits exist. The prior used for the local fit is the one used in the record (the covariance prior if
   enabled).
2. **Pass 2** builds, for each layer, the line fitted through the FMT hits (the reference line of that layer plus the
   fitted local corrections) and applies the original acceptance to it. Hits that fail are dropped (a track with fewer
   than `match.minLayers` is dropped) and the local fit is redone.
3. **The record** is written about the fitted line: the residual is taken from the fitted line, the local and global
   derivatives (and the sector nuisance terms) are evaluated on it, and the prior rows measure minus the fitted
   correction instead of zero. The residual and calibration statistics in the summary and the residual CSV still refer to
   the reference line, so they are comparable with runs without the option. The toy's `toy.derivLine` is ignored.
   The summary prints how many measurements and tracks the fitted-line acceptance dropped.

Toy validation (correlated toy, `scripts/toy_corr_study.py --extra=--match.secondPass=true`, seeds 51 to 110, 60 seeds
unless stated, diag x1 / cov x1; with the option off the results are bit-identical to before):

- noise free, nothing injected: dZ bias +0.023 +-0.007 / +0.007 +-0.005 mm (reference-line derivatives and default cuts:
  +0.049 / +0.041 mm in the paired true-line study);
- realistic toy (noise clusters, quantisation, 95 % efficiency), nothing injected: +0.047 +-0.006 / +0.043 +-0.005 mm
  without the option and +0.019 +-0.006 / +0.006 +-0.005 with it (paired change -0.028 +-0.001 / -0.037 +-0.001);
- realistic toy with the injected constants dX 0.8, dY -0.5, dZ 1.5 mm, rotZ 0.3 / -0.4 / 0.15 degrees (30 seeds): the dZ
  bias goes from +0.050 +-0.009 / +0.043 +-0.008 to +0.021 +-0.009 / +0.005 +-0.008 mm; the biases on dX, dY and rotZ
  (+0.007, -0.003, -0.004 degrees for diag) and the scatter of dZ (0.047 against 0.048 mm) are unchanged.

So for the covariance prior the bias is removed (every row consistent with zero), and for the diagonal prior about half
of it remains (+0.02 mm, 3 sigma). That remainder does not shrink with a wider diagonal prior (noise free, nothing
injected, diag x2 / x4: +0.055 / +0.058 without and +0.026 / +0.026 with the option), so it is not the width of the
prior; it is specific to the diagonal prior, which ignores the x0-tx correlation of -0.95 of the toy's reference errors.
That is an interpretation: it was not tested separately.

Data (RG-D control files, 8 iterations with the window schedule 12, 10, 8, 6, 5, 4, 4, 4 mm, start table
`rgd_rigid10mm_flipped.txt`, whole files; `track.prior=cov`, scale 1, `matchPrior=diag` for the cov rows). The runs with
the option off reproduce the earlier constants exactly. dZ1 (mm) without / with the option:

- diag: torus - 25.629 / 25.604, torus + 19.005 / 19.088, gap (torus - minus torus +) 6.624 / 6.516;
- cov: torus - 26.162 / 26.140, torus + 19.718 / 19.788, gap 6.444 / 6.352.

The gap shrinks by 0.108 mm (diag) and 0.092 mm (cov), 1.6 % and 1.4 %: the sign and the order of magnitude of the
polarity difference estimated from the edge counts above (0.09 to 0.25 mm), at its low end. The individual shifts
(-0.02 mm for torus -, +0.07 to +0.08 mm for torus +) are smaller than the estimate for torus -. The cov - diag
shifts of dZ1, 0.533 / 0.713 mm (torus - / +) without the option, are 0.535 / 0.699 mm with it: the edge effect is
not the origin of the difference between the priors. dX and dY change by less than 0.015 mm and rotZ1 by 0.05 degrees
for cov (0.01 for diag). The fitted-line acceptance drops 17 to 71 measurements per layer and 31 / 105 tracks (torus - /
+, cov) of about 20,000. pede converged in all eight runs.

## What it does not show

* Which set of constants is closer to the truth. Item 3 says the prior matters; nothing here says which is right.
  The residual test in item 5 uses the same DC reference, and the scale calibration uses the fitted data.
* Anything with the DC-sector nuisance terms on, or on RG-E, or on full-statistics samples.
* The covariance is the DC Kalman covariance transported to the vertex. It does not contain DC alignment, field-map or
  calibration systematics, which are probably what dominate the 1.8 mm residual core. The calibrated scale absorbs
  their size but not their correlation structure.
* The covariance banks exist only in files from a coatjava that writes them: `TBCovMat` (source `tb`) or
  `REC::CovMat` (source `rec`). The 20506 and 18329 skims and the 20173 file have neither.

## What would settle it

1. ~~A toy with correlated (x0, tx) track errors~~ done, see "Correlated-error toy" above.
2. ~~The FMT-refit vertex comparison~~ done on 20 k events per polarity, see the section above; it does not separate the
   priors. Repeat on full-statistics files.
3. Full-statistics samples of both polarities, with the sector nuisance terms on and off.
4. A floor for the unmodelled DC systematics, fitted instead of folded into one scale.

Until then the diagonal prior stays the default.
