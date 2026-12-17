# Method

## Geometry

An exact replica of coatjava `FMTFactory`: local to global is
`Ry(180) Rz(angle+rotZ) Ry(rotY) Rx(rotX) T(dX, dY, Z+dZ+hDrift/2)`. Strips are at constant local y.
The `FMT::Clusters` centroid is the local y in cm, so the residual is `centroid - localY(track)`.
Half strips (region 1 at local x<0, region 3 at x>0) are respected in the matching.

## Reference track

The DC track state at each disk (`REC::Traj` or `TimeBasedTrkg::Trajectory` FMT points, or a swim from
the vertex with the coatjava swimmer; the three agree) is treated as a straight line over the few cm
around the FMT. Tracks refitted with FMT clusters are excluded unless `track.excludeFmtRefit = false`
(then the DC-only trajectory is used, which both banks carry identically).

## Millepede model

Per measurement: the residual (mm), sigma = `meas.sigma_mm`, and 4 local parameters (track offset x, y at
`zRef` in mm and slopes in mrad) with Gaussian priors equal to the DC extrapolation resolution
(`track.sigmaXY_mm`, `track.sigmaSlope_mrad`, plus 1/p terms). Global derivatives
d(localY)/d(dX, dY, dZ, rotX, rotY, rotZ) are computed numerically from the perturbed transform
(mm per mm and mm per degree, CCDB units), with labels `10*layer+k`.

Per-DC-sector nuisance parameters absorb reference-track systematics: transverse offsets (labels
10s+1001/1002, mm), q/p-proportional offsets (2001/2002, mm GeV; off by default), a slope-proportional
"z-scale" (3001, mm per unit slope) and an azimuthal rotation (3002). The azimuthal rotation is in units
of **10 mrad** (0.01 rad per unit), which is what the label table and `*_nuisance.txt` files now state;
`pede.presigma.secR` is in the same unit. The transverse, z-scale and rotation offsets carry
sum-over-sectors = 0 gauge constraints. The q/p offsets and the global shear terms are not gauge-fixed,
so with a single-charge sample they can trade against dX and dY. Set `nuisance.sector = false` for
constants that go to CCDB (all shipped configs do).

A 1-D strip layer cannot see a shift along its strips. `make_steer.py` adds the constraint
`dX cos(phi) + dY sin(phi) = 0` per layer (`labels.xyMode=layer`), or `labels.xyMode=common` shares one
dX, dY for all disks. rotX and rotY are written but fixed by default.

## z gauge

Set by `pede.fix=<layer>:dZ` (pin a disk too weak to be located in z), `pede.rigidZ` (keep the spacing of
the starting constants; the `*_rigid10mm` configs use this with a 10 mm gap) or `pede.softZ` (Gaussian
constraint on each gap, needs a reference geometry).

## Matching

Candidates within `match.window_mm`. `match.mode=bestfit` picks the cluster combination with the best
local fit (priors included); `closest` picks per layer. No pede chi2 cut and no pede outlier
downweighting are applied unless the config sets `pede.chisqcut` or `pede.outlierdownweighting`, because
both bias the result toward the current geometry (the toy config turns them on because it injects random
background). The Java `match.maxChi2ndf` cut on the local track fit is on by default (15). Background is
handled by iterating with a shrinking window (`-s`).

`pede_to_ccdb.py` adds the pede corrections to the constants used for the predictions
(`new = old + delta`), so the same file format is both input and output of an iteration.

## Disk-1 frame

In some reconstructions, disk 1's strip direction is 180 deg from the `Angle` of layer 1 in
`/geometry/fmt/fmt_layer_noshim`. The alignment constants are then the only place to carry the
difference, so the starting table adds 180 deg to the rotZ of disk 1 (`*_flipped.txt`). Reconstructions
that follow the plain convention want the plain values (`*_plain.txt`). Starting from the wrong one
leaves disk 1 matching background. Classify every new file with
`scripts/check_disk1_frame.py --plain <plain start> --flipped <flipped start> file.hipo ...` before
fitting or combining files; it accepts a classification only when one start has a clear track-correlated
purity advantage on every file. The CCDB table itself is not changed.

## Polarity

The fitted disk-stack z is polarity dependent: separate fits at the two torus polarities disagree by
several mm (about 6.7 mm for RG-D runs 18329/18528). The cause is a polarity-odd tracking bias in the DC
that the fit absorbs along the weak dilation direction of the stack, so it is not an FMT effect. The
current recommendation for RG-E is to fit torus -1 data only and to use torus +1 runs for an independent
transfer check, not to fit or average constants. An equal-weight average of separate fits
(`scripts/average_align.py`) is available as a historical comparison.

## Validation

* Toy closure (`config/toy.properties`): injected dX, dY, dZ, rotZ are recovered within 1 sigma in one
  pass without background; with 15-50 random clusters per layer per event the iteration converges in
  4-5 passes to the injected values (residual biases 0.1-0.3 mm from background inside the window,
  removed by the narrow final window).
* RG-D run 18329: from the CCDB rgd_fall2023 constants the fit converges in 8 iterations (pede
  chi2/ndf 0.79, purity > 0.9, residual core 1.8 mm). Injecting +3 mm dZ / +0.5 deg rotZ on layer 2 at
  convergence is recovered by further iterations.
* RG-A run 3851 (6 disks): converges to constants in the same range as the CCDB rga_spring2018 values.
* Independent check: `scripts/fmt_refit_vertex.groovy` and `scripts/vertex_compare.py` compare the
  FMT-refit vertex width between constant sets. This measures consistency with the DC reference, not
  absolute geometry.

## Known limitations

* **Track priors are isotropic and uncorrelated.** The DC reference enters as independent Gaussian priors
  on the two offsets and two slopes (`track.sigmaXY_mm`, `track.sigmaSlope_mrad`, with 1/p terms). After
  the roughly 2 m extrapolation from the drift chambers the position and slope errors are strongly
  correlated. These priors set the weakly determined modes of the fit, in particular the common stack z,
  which is the mode that depends on polarity. Using the propagated DC covariance (`TBCovMat`) is the
  natural improvement and has not been done.
* **A matched hit is always used.** Every disk with a candidate inside the window contributes its best
  cluster; there is no "no hit" alternative with a chi2 penalty. With the pede outlier options off, a
  background hit pulls the corrections toward zero. The shrinking window limits this but does not remove it.
* **Toy closure is not an independent test of conventions.** The toy generates hits with the same
  geometry code the fit uses, so it checks the bookkeeping, labels, constraints and solver, not the
  coatjava sign and rotation conventions. Those rest on the `FMTFactory` replica in `FmtGeometry`.
* **The converter checks labels, not rank.** `pede_to_ccdb.py` refuses a result with missing floated
  labels, but it does not test that the fit was well conditioned; read the pede log for singular-matrix
  warnings after changing the gauge options.
