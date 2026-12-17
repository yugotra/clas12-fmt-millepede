package org.clas.fmt.mille;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import org.jlab.geom.prim.Point3D;

/**
 * Toy simulation used to validate the whole chain (derivatives, labels, pede
 * steering, constant update) without data. Straight tracks from the target are
 * generated; clusters are produced with a "true" geometry = the aligner's
 * geometry plus the offsets given in toy.true.L<n> = dX,dY,dZ,rX,rY,rZ (mm,deg);
 * the reference track handed to the aligner is the true line smeared by the
 * assumed DC extrapolation resolution. The fit must return the injected offsets.
 */
public class ToyEventProvider implements EventProvider {

    private final FmtGeometry truth;
    private final FmtGeometry nominal;
    private final List<Integer> layers;
    private final Random rnd;
    private final long nEvents;
    private final int tracksPerEvent;
    private final double sigmaStrip, sigmaTrack, sigmaSlope, msTrack, msSlope, eff;
    private final double thetaMin, thetaMax, pMin, pMax, vzMin, vzMax;
    private final int noise;
    private final boolean quantize;
    // correlated reference-track errors (toy.corr.*) and a systematic radial bias of the reference track (toy.bias.*)
    private final boolean corrOn;
    private final double cSigX, cSigT, cRho, cSpread, cInfl, biasR, biasS, tailFrac, tailScale;
    // vertex-covariance mode (toy.vcov.*): tracks are swum from a true vertex state with the coatjava swimmer; the
    // reference track is the swim of the vertex state perturbed by errors drawn from a lab-frame 6x6 covariance of
    // (x, y, z, theta, phi, p) built in the 25 degree tilted sector frame (rank five, var(z) = sin^2(25) var(x_t)),
    // and that covariance is what the track carries (cov6), so the aligner's vertex-to-FMT transport is exercised.
    private final boolean vcovOn;
    private final Swimmer swimmer;
    private final double vSigXt, vSigYt, vSigTh, vSigPh, vSigP, vTrueScale, torusScale, solenoidScale;
    private final String derivLine;
    private long n = 0;
    private double vcovChi2Sum = 0; private long vcovChi2N = 0; private final double[] vcovErrSum2 = new double[4];
    private List<Track> tracks;
    private List<Cluster>[] clusters;
    public final AlignmentConstants trueOffsets;

    public ToyEventProvider(Config cfg, FmtGeometry geom, List<Integer> layers, long nEvents) { this(cfg, geom, layers, nEvents, null); }

    public ToyEventProvider(Config cfg, FmtGeometry geom, List<Integer> layers, long nEvents, Swimmer swimmer) {
        this.nominal = geom;
        this.layers = layers;
        this.nEvents = nEvents;
        this.rnd = new Random(cfg.getI("toy.seed", 12345));
        this.tracksPerEvent = cfg.getI("toy.tracksPerEvent", 1);
        this.sigmaStrip = cfg.getD("toy.sigmaStrip_mm", 0.15) / 10.;
        this.quantize   = cfg.getB("toy.quantizeStrips", true);
        this.sigmaTrack = cfg.getD("toy.sigmaTrack_mm", 1.0) / 10.;
        this.msTrack    = cfg.getD("toy.sigmaTrack_msGeV_mm", 2.0) / 10.;
        this.sigmaSlope = cfg.getD("toy.sigmaSlope_mrad", 1.0) * 1e-3;
        this.msSlope    = cfg.getD("toy.sigmaSlope_msGeV_mrad", 1.0) * 1e-3;
        this.eff        = cfg.getD("toy.efficiency", 0.95);
        this.thetaMin   = cfg.getD("toy.thetaMin_deg", 7.0);
        this.thetaMax   = cfg.getD("toy.thetaMax_deg", 32.0);
        this.pMin       = cfg.getD("toy.pMin_GeV", 1.0);
        this.pMax       = cfg.getD("toy.pMax_GeV", 6.0);
        this.vzMin      = cfg.getD("toy.vzMin_cm", -5.0);
        this.vzMax      = cfg.getD("toy.vzMax_cm", 5.0);
        this.noise      = cfg.getI("toy.noiseClusters", 1);
        this.vcovOn     = cfg.getB("toy.vcov.enable", false);
        this.swimmer    = swimmer;
        this.vSigXt     = cfg.getD("toy.vcov.sigmaXt_cm", 0.6);
        this.vSigYt     = cfg.getD("toy.vcov.sigmaYt_cm", 0.6);
        this.vSigTh     = cfg.getD("toy.vcov.sigmaTheta_mrad", 0.6) * 1e-3;
        this.vSigPh     = cfg.getD("toy.vcov.sigmaPhi_mrad", 9.7) * 1e-3;
        this.vSigP      = cfg.getD("toy.vcov.sigmaPfrac", 0.006);
        this.vTrueScale = cfg.getD("toy.vcov.trueScale", 1.0);   // true errors = claimed covariance x trueScale^2
        this.torusScale = cfg.getD("toy.torus", 0.0);
        this.solenoidScale = cfg.getD("toy.solenoid", 0.0);
        if (vcovOn) {
            if (swimmer == null) throw new IllegalArgumentException("toy.vcov.enable needs the swimmer (coatjava field maps)");
            if (!cfg.get("toy.derivLine", "ref").equals("ref"))
                throw new IllegalArgumentException("toy.derivLine is not implemented for toy.vcov.enable (use ref)");
            // no default: a silent zero field would make every track a straight line
            if (!cfg.has("toy.torus") || !cfg.has("toy.solenoid"))
                throw new IllegalArgumentException("toy.vcov.enable needs toy.torus and toy.solenoid (field scales, e.g. -1 and -1)");
            swimmer.ensureField(solenoidScale, torusScale);
        }
        // Correlated errors of the reference track at zRef: (x0, tx) and (y0, ty) each have correlation toy.corr.rho,
        // core widths toy.corr.sigmaX_mm / toy.corr.sigmaSlope_mrad, times a per-track lognormal factor exp(spread * N(0,1)).
        // The covariance claimed to the aligner is the true one times toy.corr.claimInflation^2 (a Kalman covariance
        // that is too wide has inflation > 1). toy.bias.radial_mm / radialSlope_mrad shift the reference track along the
        // azimuth of the track, a systematic that no covariance describes (the polarity-odd DC bias is of this kind).
        this.corrOn  = cfg.getB("toy.corr.enable", false);
        this.cSigX   = cfg.getD("toy.corr.sigmaX_mm", 2.1);
        this.cSigT   = cfg.getD("toy.corr.sigmaSlope_mrad", 0.57);
        this.cRho    = cfg.getD("toy.corr.rho", -0.95);
        this.cSpread = cfg.getD("toy.corr.spread", 0.3);
        this.cInfl   = cfg.getD("toy.corr.claimInflation", 1.0);
        // a fraction toy.corr.tailFrac of tracks has its true error widened by toy.corr.tailScale; the claim does not know
        this.tailFrac  = cfg.getD("toy.corr.tailFrac", 0.0);
        this.tailScale = cfg.getD("toy.corr.tailScale", 3.0);
        this.biasR   = cfg.getD("toy.bias.radial_mm", 0.0);
        this.derivLine = cfg.get("toy.derivLine", "ref");   // ref | true | mid: line at which the derivatives are evaluated (experiment)
        this.biasS   = cfg.getD("toy.bias.radialSlope_mrad", 0.0);
        // truth = nominal geometry (zero constants) + true offsets, independent of the constants the
        // aligner currently uses (so that iterations converge to a fixed target); toy.relative=true adds
        // the offsets to the aligner's constants instead (single-pass closure tests)
        AlignmentConstants t = cfg.getB("toy.relative", false) ? geom.alignment().copy() : new AlignmentConstants(geom.nLayers);
        trueOffsets = new AlignmentConstants(geom.nLayers);
        for (int L = 1; L <= geom.nLayers; L++) {
            List<Double> off = cfg.getDoubleList("toy.true.L" + L, "0,0,0,0,0,0");
            for (int k = 0; k < Math.min(6, off.size()); k++) { trueOffsets.set(L, k, off.get(k)); t.add(L, k, off.get(k)); }
        }
        this.truth = geom.withAlignment(t);
        System.out.println("[toy] true offsets (to be recovered by the fit):\n" + trueOffsets);
    }

    private double gaus(double s) { return s * rnd.nextGaussian(); }

    @Override
    @SuppressWarnings("unchecked")
    public boolean next() {
        if (n >= nEvents) {
            if (vcovOn && vcovChi2N > 0 && n == nEvents) {
                System.out.printf(java.util.Locale.US, "[toy] vertex-covariance consistency on %d tracks: mean chi2 of (reference - true) against the derived line covariance %.3f (4 degrees of freedom expected 4); mean e^2/var: x0 %.3f y0 %.3f tx %.3f ty %.3f%n",
                        vcovChi2N, vcovChi2Sum / vcovChi2N, vcovErrSum2[0] / vcovChi2N, vcovErrSum2[1] / vcovChi2N, vcovErrSum2[2] / vcovChi2N, vcovErrSum2[3] / vcovChi2N);
                n++;
            }
            return false;
        }
        n++;
        tracks = new ArrayList<>();
        clusters = new List[nominal.nLayers];
        for (int i = 0; i < nominal.nLayers; i++) clusters[i] = new ArrayList<>();
        int cidx = 0;
        if (vcovOn) { fillVcov(); return true; }
        for (int it = 0; it < tracksPerEvent; it++) {
            double p = pMin + rnd.nextDouble() * (pMax - pMin);
            double th = Math.toRadians(thetaMin + rnd.nextDouble() * (thetaMax - thetaMin));
            double ph = rnd.nextDouble() * 2 * Math.PI;
            double vz = vzMin + rnd.nextDouble() * (vzMax - vzMin);
            double sx = Math.tan(th) * Math.cos(ph), sy = Math.tan(th) * Math.sin(ph);
            double zRef = truth.meanPlaneZ(layers);
            TrackLine trueLine = new TrackLine(zRef, sx * (zRef - vz), sy * (zRef - vz), sx, sy);
            // clusters from the true geometry
            for (int L : layers) {
                Point3D loc = truth.frame(L).local(trueLine);
                if (loc == null) continue;
                double r = Math.hypot(loc.x(), loc.y());
                if (r < truth.beamHole || r > truth.rMax) continue;
                if (rnd.nextDouble() > eff) continue;
                double y = loc.y() + gaus(sigmaStrip);
                addCluster(L, y, loc.x() < 0, cidx++);
            }
            for (int L : layers) {
                for (int k = 0; k < noise; k++) {
                    double y = (rnd.nextDouble() * 2 - 1) * truth.rMax;
                    addCluster(L, y, rnd.nextBoolean(), cidx++);
                }
            }
            // reference track = true line smeared (DC extrapolation resolution)
            double sPos = Math.hypot(sigmaTrack, msTrack / p), sSlp = Math.hypot(sigmaSlope, msSlope / p);
            TrackLine ref = trueLine.copy();
            double[][] claim = null;
            if (corrOn) {
                double f = Math.exp(cSpread * rnd.nextGaussian());
                double ft = (tailFrac > 0 && rnd.nextDouble() < tailFrac) ? f * tailScale : f;
                double sx0 = cSigX * ft, st = cSigT * ft, rs = Math.sqrt(1 - cRho * cRho);
                double ux = rnd.nextGaussian(), vx = rnd.nextGaussian(), uy = rnd.nextGaussian(), vy = rnd.nextGaussian();
                ref.xr += sx0 * ux / 10.;                          ref.sx += st * (cRho * ux + rs * vx) * 1e-3;
                ref.yr += sx0 * uy / 10.;                          ref.sy += st * (cRho * uy + rs * vy) * 1e-3;
                double k2 = cInfl * cInfl * f * f;
                claim = new double[4][4];
                claim[0][0] = claim[1][1] = k2 * cSigX * cSigX;
                claim[2][2] = claim[3][3] = k2 * cSigT * cSigT;
                claim[0][2] = claim[2][0] = claim[1][3] = claim[3][1] = k2 * cRho * cSigX * cSigT;
            } else {
                ref.xr += gaus(sPos); ref.yr += gaus(sPos); ref.sx += gaus(sSlp); ref.sy += gaus(sSlp);
            }
            if (biasR != 0 || biasS != 0) {
                ref.xr += biasR / 10. * Math.cos(ph); ref.yr += biasR / 10. * Math.sin(ph);
                ref.sx += biasS * 1e-3 * Math.cos(ph); ref.sy += biasS * 1e-3 * Math.sin(ph);
            }
            Track t = new Track();
            t.toyCov = claim;
            t.index = it; t.id = it; t.q = rnd.nextBoolean() ? -1 : 1; t.pid = t.q < 0 ? 11 : 2212;
            t.sector = 1 + (int) (Math.floor((Math.toDegrees(ph) + 30 + 360) / 60.) % 6);
            double dz = 1 / Math.sqrt(1 + ref.sx * ref.sx + ref.sy * ref.sy);
            t.px = p * ref.sx * dz; t.py = p * ref.sy * dz; t.pz = p * dz; t.p = p;
            t.vz = vz; t.ndf = 20; t.chi2 = 20;
            for (int L : layers) {
                Point3D g = nominal.frame(L).global(ref);
                t.states.put(L, new Track.State(g.x(), g.y(), g.z(), ref.sx * dz, ref.sy * dz, dz));
            }
            if (!derivLine.equals("ref")) {
                TrackLine d = trueLine.copy();
                if (derivLine.equals("mid")) { d.xr = 0.5 * (trueLine.xr + ref.xr); d.yr = 0.5 * (trueLine.yr + ref.yr); d.sx = 0.5 * (trueLine.sx + ref.sx); d.sy = 0.5 * (trueLine.sy + ref.sy); }
                else if (!derivLine.equals("true")) throw new IllegalArgumentException("toy.derivLine must be ref, true or mid");
                double dzd = 1 / Math.sqrt(1 + d.sx * d.sx + d.sy * d.sy);
                t.derivStates = new java.util.HashMap<>();
                for (int L : layers) {
                    Point3D g = nominal.frame(L).global(d);
                    t.derivStates.put(L, new Track.State(g.x(), g.y(), g.z(), d.sx * dzd, d.sy * dzd, dzd));
                }
            }
            tracks.add(t);
        }
        return true;
    }


    /** Lab-frame vertex covariance (x, y, z, theta, phi, p; cm, rad, GeV) of the tilted-frame errors, for a track of this sector and momentum. */
    public static double[][] vertexCov(int sector, double p, double sXt, double sYt, double sTh, double sPh, double sPfrac) {
        double psi = Math.toRadians((sector - 1) * 60.), c25 = Math.cos(Math.toRadians(25)), s25 = Math.sin(Math.toRadians(25));
        double[][] a = new double[6][5];
        a[0][0] = Math.cos(psi) * c25; a[1][0] = Math.sin(psi) * c25; a[2][0] = -s25;   // x_t: rotate about y by 25 deg, then about z by the sector angle
        a[0][1] = -Math.sin(psi);      a[1][1] = Math.cos(psi);                         // y_t
        a[3][2] = 1; a[4][3] = 1; a[5][4] = 1;                                           // theta, phi, p
        double[] s = {sXt, sYt, sTh, sPh, sPfrac * p};
        double[][] c = new double[6][6];
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) for (int k = 0; k < 5; k++) c[i][j] += a[i][k] * s[k] * s[k] * a[j][k];
        return c;
    }

    private void fillVcov() {
        for (int it = 0; it < tracksPerEvent; it++) {
            double p = pMin + rnd.nextDouble() * (pMax - pMin);
            double th = Math.toRadians(thetaMin + rnd.nextDouble() * (thetaMax - thetaMin));
            double ph = rnd.nextDouble() * 2 * Math.PI;
            double vz = vzMin + rnd.nextDouble() * (vzMax - vzMin);
            int q = rnd.nextBoolean() ? -1 : 1;
            double zRef = truth.meanPlaneZ(layers);
            double[] tl = swimmer.swimToZ(0, 0, vz, th, ph, p, q, zRef);
            if (tl == null) continue;
            TrackLine trueLine = new TrackLine(zRef, tl[0] / 10., tl[1] / 10., tl[2] * 1e-3, tl[3] * 1e-3);
            int cidx0 = 0; for (List<Cluster> cl : clusters) cidx0 += cl.size();
            int cidx = cidx0;
            for (int L : layers) {
                Point3D loc = truth.frame(L).local(trueLine);
                if (loc == null) continue;
                double r = Math.hypot(loc.x(), loc.y());
                if (r < truth.beamHole || r > truth.rMax) continue;
                if (rnd.nextDouble() > eff) continue;
                addCluster(L, loc.y() + gaus(sigmaStrip), loc.x() < 0, cidx++);
            }
            for (int L : layers) for (int k = 0; k < noise; k++) addCluster(L, (rnd.nextDouble() * 2 - 1) * truth.rMax, rnd.nextBoolean(), cidx++);
            int sector = 1 + (int) (Math.floor((Math.toDegrees(ph) + 30 + 360) / 60.) % 6);
            double[][] c6 = vertexCov(sector, p, vSigXt, vSigYt, vSigTh, vSigPh, vSigP);
            // true errors: five independent tilted-frame draws mapped to the lab (same A as in vertexCov), times trueScale
            double psi = Math.toRadians((sector - 1) * 60.), c25 = Math.cos(Math.toRadians(25)), s25 = Math.sin(Math.toRadians(25));
            double ex = vTrueScale * vSigXt * rnd.nextGaussian(), ey = vTrueScale * vSigYt * rnd.nextGaussian();
            double[] v = {Math.cos(psi) * c25 * ex - Math.sin(psi) * ey, Math.sin(psi) * c25 * ex + Math.cos(psi) * ey, vz - s25 * ex,
                          th + vTrueScale * vSigTh * rnd.nextGaussian(), ph + vTrueScale * vSigPh * rnd.nextGaussian(),
                          p + vTrueScale * vSigP * p * rnd.nextGaussian()};
            double[] rl = swimmer.swimToZ(v[0], v[1], v[2], v[3], v[4], v[5], q, zRef);
            if (rl == null) continue;
            TrackLine ref = new TrackLine(zRef, rl[0] / 10., rl[1] / 10., rl[2] * 1e-3, rl[3] * 1e-3);
            Track t = new Track();
            t.index = it; t.id = it; t.q = q; t.pid = q < 0 ? 11 : 2212; t.sector = sector;
            double st = Math.sin(v[3]);
            t.px = v[5] * st * Math.cos(v[4]); t.py = v[5] * st * Math.sin(v[4]); t.pz = v[5] * Math.cos(v[3]); t.p = v[5];
            t.vx = v[0]; t.vy = v[1]; t.vz = v[2]; t.ndf = 20; t.chi2 = 20;
            t.cov6 = c6;
            double dz = 1 / Math.sqrt(1 + ref.sx * ref.sx + ref.sy * ref.sy);
            for (int L : layers) {
                Point3D g = nominal.frame(L).global(ref);
                t.states.put(L, new Track.State(g.x(), g.y(), g.z(), ref.sx * dz, ref.sy * dz, dz));
            }
            // consistency of the toy itself: (reference - true) line parameters against the covariance the aligner will derive
            double[][] lc = swimmer.lineCovariance(t, zRef);
            if (lc != null) {
                double[] e = {rl[0] - tl[0], rl[1] - tl[1], rl[2] - tl[2], rl[3] - tl[3]};
                double[][] inv = Cov.invertSpd(lc);
                if (inv != null) {
                    double c2 = 0; for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) c2 += e[a] * inv[a][b] * e[b];
                    vcovChi2Sum += c2; vcovChi2N++;
                    for (int a = 0; a < 4; a++) vcovErrSum2[a] += e[a] * e[a] / lc[a][a];
                }
            }
            tracks.add(t);
        }
    }

    private void addCluster(int L, double y, boolean xNegative, int idx) {
        if (Math.abs(y) > truth.rMax) return;
        // nearest strip: search the strip whose centre is closest, respecting the half-strip regions
        int best = -1; double bd = 1e9;
        for (int s = 1; s <= truth.nStrips; s++) {
            int reg = truth.region(s);
            if (reg == 1 && !xNegative) continue;
            if (reg == 3 && xNegative) continue;
            double d = Math.abs(truth.stripLocalY(s) - y);
            if (d < bd) { bd = d; best = s; }
        }
        if (best < 0) return;
        Cluster c = new Cluster();
        c.index = idx; c.layer = L; c.size = 1 + (rnd.nextDouble() < 0.4 ? 1 : 0);
        c.seedStrip = best; c.region = truth.region(best);
        c.centroid = quantize ? truth.stripLocalY(best) : y;
        c.centroidError = truth.pitch / Math.sqrt(12.);
        c.energy = 100; c.time = 200; c.trackIndex = -1;
        clusters[L - 1].add(c);
    }

    @Override public int run() { return 0; }
    @Override public double torus() { return torusScale; }
    @Override public double solenoid() { return solenoidScale; }
    @Override public List<Track> tracks() { return tracks; }
    @Override public List<Cluster>[] clusters() { return clusters; }
    @Override public long eventsRead() { return n; }
}
