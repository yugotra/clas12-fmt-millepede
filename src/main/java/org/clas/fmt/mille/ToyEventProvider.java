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
    private long n = 0;
    private List<Track> tracks;
    private List<Cluster>[] clusters;
    public final AlignmentConstants trueOffsets;

    public ToyEventProvider(Config cfg, FmtGeometry geom, List<Integer> layers, long nEvents) {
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
        if (n >= nEvents) return false;
        n++;
        tracks = new ArrayList<>();
        clusters = new List[nominal.nLayers];
        for (int i = 0; i < nominal.nLayers; i++) clusters[i] = new ArrayList<>();
        int cidx = 0;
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
            tracks.add(t);
        }
        return true;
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
    @Override public double torus() { return 0; }
    @Override public double solenoid() { return 0; }
    @Override public List<Track> tracks() { return tracks; }
    @Override public List<Cluster>[] clusters() { return clusters; }
    @Override public long eventsRead() { return n; }
}
