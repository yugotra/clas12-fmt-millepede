package org.clas.fmt.mille;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import org.jlab.geom.prim.Point3D;

/**
 * The event loop: matches FMT clusters to the reference tracks, computes the
 * residuals in the strip coordinate and their derivatives with respect to the
 * alignment (global) and track (local) parameters, and writes one Millepede
 * record per track. Also accumulates monitoring statistics and an optional CSV.
 *
 * Global parameters and labels
 *   FMT layer L, parameter k (0..5 = dX,dY,dZ,rotX,rotY,rotZ):   10*L + k + 1
 *   common dX, dY (labels.xyMode=common):                          1, 2
 *   DC-sector nuisance offsets of the reference tracks (mm):      1000 + 10*s + {1,2}   (x, y)
 *   q/p-proportional sector offsets (mm*GeV):                     2000 + 10*s + {1,2}
 */
public class Aligner {

    // ---- configuration ----
    private final FmtGeometry geom;
    private final List<Integer> layers;
    private final MilleWriter mille;
    private final double zRef;
    private final int nLocal;
    private final double sigmaMeasMm; private final boolean useBankError; private final double sigmaSizeScale;
    private final double sigXY, sigXYms, sigSlope, sigSlopeMs;
    private final double pMin, pMax, chi2ndfMax, vzMin, vzMax, thetaMin, thetaMax;
    private final int ndfMin, chargeSel;
    private final List<Integer> pids, sectors;
    private final boolean excludeRefit;
    private final int cluMinSize, cluMaxSize; private final double cluMinE, cluTMin, cluTMax;
    /** select events by their FMT cluster multiplicity in the active layers, a proxy for the background level */
    private final int evtMinClusters, evtMaxClusters;
    /** select a slice of a run by event number, to look for time dependence within it */
    private final long evtNumberMin, evtNumberMax;
    private final double window, ambigGap, rMin, rMax, xMargin;
    /** Two-pass mode: the match uses a widened acceptance; acceptance and derivatives are then decided on the line fitted through the FMT hits. */
    private final boolean secondPass;
    private final double pass1Relax;
    private final long[] nPass2Drop;
    private long nPass2Track = 0;
    private final boolean unique, bestFit;
    private final int maxCand; private final double maxChi2ndf, ambigDeltaChi2;
    private final int minLayers;
    private final boolean commonXY;
    private final boolean[] writeParam = new boolean[AlignmentConstants.NPAR];
    private final boolean nuisSector, nuisSectorQP, nuisSectorScale, nuisSectorRot, nuisShear;
    /** known per-sector track corrections applied before matching: ox, oy [mm], qpx, qpy [mm GeV], zs [mm per unit slope], rs [10 mrad = 0.01 rad per unit];
     *  row 0 columns 6,7 hold the global shear terms s1, s2 [mm per 10 cm] */
    private final double[][] sectorOffset = new double[7][8];
    private final PrintWriter csv; private final long csvMax; private long csvRows = 0;
    private final PrintWriter scan; private final double scanWindow; // diagnostic: every cluster near the prediction

    // ---- statistics ----
    private long nEvents = 0, nTracks = 0, nTracksPass = 0, nRecords = 0, nMeasTot = 0, nChi2Cut = 0, nAmbigTrack = 0, nFewLayers = 0;
    private long nEvtCluCut = 0, nCluSum = 0, nCluEvents = 0;
    private final long[] nAttempt, nNoState, nOutAcc, nNoCand, nAmbig, nMatch;
    // predicted hits by signed distance [mm, + inside] to the nearer radial acceptance edge (rMin, rMax), before the cut
    private static final double[] EDGE_BINS = {-8, -4, -2, 0, 2, 4, 8};
    private long[][][] edgeHist;   // [0 = inner edge rMin, 1 = outer edge rMax][layer][bin]; each hit counts at the nearer edge
    private final int NB = 1000; private final double HMAX = 25.0; // residual histograms in mm
    private final long[][] hist;
    private final double[] sumR, sumR2; private final long[] nR;
    private final long[] hChi2 = new long[200];
    /** measurements by torus polarity: 0 = negative, 1 = positive, 2 = field off */
    private final long[] nByTorus = new long[3];

    // ---- optional covariance prior from TimeBasedTrkg::TBCovMat (track.prior = cov) ----
    private final boolean priorCov;
    private final double covScale, covFloorXY, covFloorSlope;
    /** true: the combination search, ambiguity cut and chi2 cut use the covariance prior; false (default): the diagonal prior */
    private final boolean matchWithCov;
    private Swimmer swimmer;
    private long nCovUsed = 0, nCovMissing = 0, nCovBad = 0;
    private final List<float[]> covStats = new ArrayList<>();   // sigma x0, sigma tx, corr, diag sigma x0, diag sigma tx (capped)

    public void setSwimmer(Swimmer s) { this.swimmer = s; }

    // calibration of the prior: r^2, meas sigma^2, d C d^T (cov prior as used) and d D d^T (diagonal prior) per matched hit
    private final List<float[]> calib = new ArrayList<>();

    /** Scale s such that median(r^2 / (sigma^2 + s q)) equals the median of chi2 with one degree of freedom. */
    private static double calibratedScale(List<float[]> rows, int qCol) {
        double lo = 1e-4, hi = 1e3;
        for (int it = 0; it < 80; it++) {
            double mid = Math.sqrt(lo * hi);
            double[] v = new double[rows.size()];
            for (int i = 0; i < v.length; i++) { float[] r = rows.get(i); v[i] = r[0] / (r[1] + mid * r[qCol]); }
            java.util.Arrays.sort(v);
            if (v[v.length / 2] > 0.4549) lo = mid; else hi = mid;
        }
        return Math.sqrt(lo * hi);
    }

    /** Solution of the local fit (corrections to the reference line: x0, y0 [mm], tx, ty [mrad]) with the prior used in the record. */
    private double[] localSolution(List<Meas> ms, Track t) {
        double[][] pc = priorCovOf(t);
        LocalFit f = pc != null ? new LocalFit(nLocal, pc) : new LocalFit(nLocal, priorSigmas(t.p));
        for (Meas m : ms) f.add(m.resid, m.dl, m.sigma);
        f.solve();
        return f.q;
    }

    /** The reference line corrected by the local parameters a (x0, y0 [mm], tx, ty [mrad]). */
    private static TrackLine fitLine(TrackLine ref, double[] a) {
        TrackLine l = ref.copy();
        l.xr += a[0] / 10.; l.yr += a[1] / 10.; l.sx += a[2] * 1e-3; l.sy += a[3] * 1e-3;
        return l;
    }

    /** The line at which derivatives are evaluated: the reference line, or (toy experiments) the track's derivStates. */
    private TrackLine derivLine(Track t, int L, TrackLine ref, int sec, double qp) {
        if (t.derivStates == null) return ref;
        Track.State s = t.derivStates.get(L);
        if (s == null) return ref;
        TrackLine d = TrackLine.fromPointDir(zRef, s.x, s.y, s.z, s.cx, s.cy, s.cz);
        applySectorCorrection(d, sec, qp);
        return d;
    }

    /** Prior covariance of (x0, y0, tx, ty) [mm, mrad] for this track, or null to use the diagonal prior. */
    private double[][] priorCovOf(Track t) {
        if (!priorCov || nLocal != 4) return null;
        if (t.priorCovTried) return t.priorCov4;
        t.priorCovTried = true;
        double[][] c;
        if (t.toyCov != null) {
            c = new double[4][4];
            for (int i = 0; i < 4; i++) c[i] = t.toyCov[i].clone();
        } else {
            if (swimmer == null || !swimmer.isReady() || t.cov6 == null) { nCovMissing++; return null; }
            c = swimmer.lineCovariance(t, zRef);
        }
        if (c == null) { nCovBad++; return null; }
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) c[i][j] *= covScale;
        c[0][0] += covFloorXY * covFloorXY; c[1][1] += covFloorXY * covFloorXY;
        c[2][2] += covFloorSlope * covFloorSlope; c[3][3] += covFloorSlope * covFloorSlope;
        if (Cov.cholesky(c) == null) { nCovBad++; return null; }
        t.priorCov4 = c;
        nCovUsed++;
        if (covStats.size() < 200000)
            covStats.add(new float[]{(float) Math.sqrt(c[0][0]), (float) Math.sqrt(c[2][2]), (float) (c[0][2] / Math.sqrt(c[0][0] * c[2][2])),
                    (float) sigmaPos(t.p), (float) sigmaSlope(t.p)});
        return c;
    }

    private static class Meas {
        int layer; double resid, sigma; double[] dg, dl; TrackLine line; Cluster clu; double lx, ly; Point3D g; double pull; double d2 = -1;
    }

    public Aligner(Config cfg, FmtGeometry geom, List<Integer> layers, MilleWriter mille, String csvFile) throws IOException {
        this.geom = geom; this.layers = layers; this.mille = mille;
        double zr = cfg.getD("track.zRef_cm", 0);
        this.zRef = zr != 0 ? zr : geom.meanPlaneZ(layers);
        this.nLocal = cfg.getI("track.nLocal", 4);
        if (nLocal != 0 && nLocal != 2 && nLocal != 4) throw new IllegalArgumentException("track.nLocal must be 0, 2 or 4");
        this.sigmaMeasMm = cfg.getD("meas.sigma_mm", 0.15);
        this.useBankError = cfg.getB("meas.useBankError", false);
        this.sigmaSizeScale = cfg.getD("meas.sigmaSizeScale", 0.0);
        this.sigXY = cfg.getD("track.sigmaXY_mm", 1.5);
        this.sigXYms = cfg.getD("track.sigmaXY_msGeV_mm", 2.0);
        this.sigSlope = cfg.getD("track.sigmaSlope_mrad", 1.0);
        this.sigSlopeMs = cfg.getD("track.sigmaSlope_msGeV_mrad", 1.0);
        this.priorCov = cfg.get("track.prior", "diag").equalsIgnoreCase("cov");
        this.covScale = cfg.getD("track.cov.scale", 1.0);
        this.covFloorXY = cfg.getD("track.cov.floorXY_mm", 0.0);
        this.covFloorSlope = cfg.getD("track.cov.floorSlope_mrad", 0.0);
        this.matchWithCov = cfg.get("track.cov.matchPrior", "diag").equalsIgnoreCase("cov");
        this.pMin = cfg.getD("track.pMin_GeV", 1.0);
        this.pMax = cfg.getD("track.pMax_GeV", 100.0);
        this.chi2ndfMax = cfg.getD("track.chi2ndfMax", 1e9);
        this.ndfMin = cfg.getI("track.ndfMin", 0);
        this.vzMin = cfg.getD("track.vzMin_cm", -1e9);
        this.vzMax = cfg.getD("track.vzMax_cm", 1e9);
        this.thetaMin = cfg.getD("track.thetaMin_deg", 0);
        this.thetaMax = cfg.getD("track.thetaMax_deg", 90);
        this.chargeSel = cfg.getI("track.charge", 0);
        this.pids = cfg.getIntList("track.pids", "");
        this.sectors = cfg.getIntList("track.sectors", "");
        this.excludeRefit = cfg.getB("track.excludeFmtRefit", true);
        this.cluMinSize = cfg.getI("cluster.minSize", 1);
        this.cluMaxSize = cfg.getI("cluster.maxSize", 6);
        this.cluMinE = cfg.getD("cluster.minEnergy", 0);
        this.cluTMin = cfg.getD("cluster.timeMin", -1e9);
        this.cluTMax = cfg.getD("cluster.timeMax", 1e9);
        this.evtMinClusters = cfg.getI("event.minClusters", 0);
        this.evtMaxClusters = cfg.getI("event.maxClusters", 1000000);
        this.evtNumberMin = (long) cfg.getD("event.numberMin", 0);
        this.evtNumberMax = (long) cfg.getD("event.numberMax", 0);
        this.window = cfg.getD("match.window_mm", 6.0) / 10.;
        this.bestFit = cfg.get("match.mode", "bestfit").equalsIgnoreCase("bestfit");
        this.maxCand = cfg.getI("match.maxCandidates", 5);
        this.maxChi2ndf = cfg.getD("match.maxChi2ndf", 15.0);
        this.ambigDeltaChi2 = cfg.getD("match.ambigDeltaChi2", 3.0);
        this.ambigGap = cfg.getD("match.ambigGap_mm", 2.0) / 10.;
        this.unique = cfg.getB("match.unique", true);
        this.rMin = cfg.getD("match.rMin_cm", geom.beamHole + 0.2);
        this.rMax = cfg.getD("match.rMax_cm", geom.rMax - 0.2);
        this.xMargin = cfg.getD("match.xMargin_cm", 0.2);
        this.secondPass = cfg.getB("match.secondPass", false);
        this.pass1Relax = cfg.getD("match.pass1Relax_mm", 20.0) / 10.;
        if (secondPass && nLocal != 4) throw new IllegalArgumentException("match.secondPass needs track.nLocal = 4");
        this.minLayers = cfg.getI("match.minLayers", 2);
        this.commonXY = cfg.get("labels.xyMode", "layer").equalsIgnoreCase("common");
        List<String> wp = cfg.getStringList("labels.params", "dX,dY,dZ,rotX,rotY,rotZ");
        String[] names = {"dX", "dY", "dZ", "rotX", "rotY", "rotZ"};
        for (int k = 0; k < 6; k++) writeParam[k] = wp.contains(names[k]);
        this.nuisSector = cfg.getB("nuisance.sector", true);
        this.nuisSectorQP = cfg.getB("nuisance.sectorQP", false);
        this.nuisSectorScale = cfg.getB("nuisance.sectorScale", true);
        this.nuisSectorRot = cfg.getB("nuisance.sectorRot", true);
        this.nuisShear = cfg.getB("nuisance.shear", false);
        String nf = cfg.get("nuisance.file", "");
        if (!nf.isEmpty()) readSectorOffsets(nf);
        this.csvMax = cfg.getI("csv.maxRows", 500000);
        // Diagnostic dump: for every track-layer crossing, every cluster of that layer within
        // scan.window_mm of the prediction, before any region cut, ambiguity test or best-fit choice.
        // This is the only way to see whether a layer has a track-correlated peak at all, since the
        // matched sample is by construction the one the matching already believes in.
        String scanFile = cfg.get("scan.file", "");
        this.scanWindow = cfg.getD("scan.window_mm", 60.0) / 10.;
        this.scan = scanFile.isEmpty() ? null : new PrintWriter(scanFile);
        if (scan != null) scan.println("lpred,lclus,resid_mm,lx_cm,ly_cm,region,seed,size,energy,time,p,sector,inAcc,trackIndex,tid,q");
        this.csv = csvFile == null ? null : new PrintWriter(csvFile);
        if (csv != null) csv.println("event,run,layer,resid_mm,lx_cm,ly_cm,gx_cm,gy_cm,gz_cm,p,theta,phi,sector,q,pid,size,energy,seed,region,nmatch,chi2,pull,refit,sigma_mm,time,d2_mm");
        int n = geom.nLayers + 1;
        nAttempt = new long[n]; nNoState = new long[n]; nOutAcc = new long[n]; nNoCand = new long[n]; nAmbig = new long[n]; nMatch = new long[n]; nPass2Drop = new long[n];
        hist = new long[n][NB]; sumR = new double[n]; sumR2 = new double[n]; nR = new long[n];
        System.out.printf(Locale.US, "[fmt-mille] zRef=%.3f cm, nLocal=%d, labels xyMode=%s, params=%s, match.mode=%s window=%.1f mm maxChi2ndf=%.1f, nuisance sector=%b sectorQP=%b sectorScale=%b sectorRot=%b shear=%b%n",
                zRef, nLocal, commonXY ? "common" : "layer", wp, bestFit ? "bestfit" : "closest", window * 10, maxChi2ndf, nuisSector, nuisSectorQP, nuisSectorScale, nuisSectorRot, nuisShear);
    }

    /** Reads per-sector track offsets (from a previous iteration): "sector ox_mm oy_mm [qpx qpy]". */
    private void readSectorOffsets(String fn) throws IOException {
        try (BufferedReader br = new BufferedReader(new FileReader(fn))) {
            String line;
            while ((line = br.readLine()) != null) {
                String s = line.trim();
                if (s.isEmpty() || s.startsWith("#")) continue;
                String[] t = s.split("\\s+");
                int sec = Integer.parseInt(t[0]);
                if (sec < 0 || sec > 6) continue;
                for (int k = 0; k < 8 && k + 1 < t.length; k++) sectorOffset[sec][k] = Double.parseDouble(t[k + 1]);
            }
        }
        System.out.println("[fmt-mille] applying known DC-sector track offsets from " + fn);
    }

    /** Millepede label of alignment parameter k (0..5) of a layer. */
    public int label(int layer, int k) {
        if (commonXY && k < 2) return 1 + k;
        return 10 * layer + k + 1;
    }
    public static int sectorLabel(int sector, int xy)   { return 1000 + 10 * sector + xy + 1; }
    public static int sectorQPLabel(int sector, int xy) { return 2000 + 10 * sector + xy + 1; }
    public static int sectorScaleLabel(int sector)      { return 3000 + 10 * sector + 1; }
    public static int sectorRotLabel(int sector)        { return 3000 + 10 * sector + 2; }
    public static final int SHEAR1_LABEL = 4001, SHEAR2_LABEL = 4002;

    /** Apply the known per-sector reference-track corrections to a line (all in cm inside). */
    private void applySectorCorrection(TrackLine line, int sec, double qp) {
        double[] o = sectorOffset[sec];
        double dx = o[0] + o[2] * qp + o[4] * line.sx - 0.01 * o[5] * line.yr * 10.;   // mm
        double dy = o[1] + o[3] * qp + o[4] * line.sy + 0.01 * o[5] * line.xr * 10.;   // mm
        // global anisotropic scale / shear of the track pattern (traceless, rotation-free linear map)
        double s1 = sectorOffset[0][6], s2 = sectorOffset[0][7];
        dx += s1 * line.xr / 10. + s2 * line.yr / 10.;
        dy += s2 * line.xr / 10. - s1 * line.yr / 10.;
        line.xr += dx / 10.;
        line.yr += dy / 10.;
    }

    public double sigmaPos(double p)   { return Math.hypot(sigXY, p > 0 ? sigXYms / p : 0); }
    public double sigmaSlope(double p) { return Math.hypot(sigSlope, p > 0 ? sigSlopeMs / p : 0); }

    /** Per-cut rejection counters, printed in the summary: p, ndf, chi2, vz, theta, charge, pid, sector, refit. */
    public final long[] trackCut = new long[9];

    private boolean passTrack(Track t) {
        if (t.p < pMin || t.p > pMax) { trackCut[0]++; return false; }
        if (t.ndf < ndfMin) { trackCut[1]++; return false; }
        if (t.ndf > 0 && t.chi2 / t.ndf > chi2ndfMax) { trackCut[2]++; return false; }
        if (t.vz < vzMin || t.vz > vzMax) { trackCut[3]++; return false; }
        double th = t.theta();
        if (th < thetaMin || th > thetaMax) { trackCut[4]++; return false; }
        if (chargeSel != 0 && t.q != chargeSel) { trackCut[5]++; return false; }
        if (!pids.isEmpty() && !pids.contains(t.pid)) { trackCut[6]++; return false; }
        if (!sectors.isEmpty() && !sectors.contains(t.sector)) { trackCut[7]++; return false; }
        if (excludeRefit && t.fmtRefit) { trackCut[8]++; return false; }
        return true;
    }

    private boolean passCluster(Cluster c) {
        return c.size >= cluMinSize && c.size <= cluMaxSize && c.energy >= cluMinE && c.time >= cluTMin && c.time <= cluTMax;
    }

    private double[] priorSigmas(double p) {
        double[] s = new double[nLocal];
        for (int i = 0; i < nLocal; i++) s[i] = i < 2 ? sigmaPos(p) : sigmaSlope(p);
        return s;
    }

    private double fitChi2(List<Meas> ms, Track t, double[] pull) {
        double p = t.p;
        double[][] pc = matchWithCov ? priorCovOf(t) : null;
        LocalFit f = pc != null ? new LocalFit(nLocal, pc) : new LocalFit(nLocal, priorSigmas(p));
        for (Meas m : ms) f.add(m.resid, m.dl, nLocal == 0 ? Math.hypot(m.sigma, sigmaPos(p)) : m.sigma);
        double chi2 = f.solve();
        if (pull != null) {
            for (int i = 0; i < ms.size(); i++) {
                Meas m = ms.get(i);
                double pred = 0; for (int j = 0; j < nLocal; j++) pred += m.dl[j] * f.q[j];
                pull[i] = (m.resid - pred) / (nLocal == 0 ? Math.hypot(m.sigma, sigmaPos(p)) : m.sigma);
            }
        }
        return chi2;
    }

    public void processEvent(EventProvider ev) throws IOException {
        nEvents++;
        final int torusBin = Math.abs(ev.torus()) < 1e-6 ? 2 : (ev.torus() < 0 ? 0 : 1);
        if (evtNumberMax > 0 && (ev.eventNumber() < evtNumberMin || ev.eventNumber() > evtNumberMax)) return;
        List<Cluster>[] clusters = ev.clusters();
        for (List<Cluster> cl : clusters) for (Cluster c : cl) if (c.region == 0) c.region = geom.region(c.seedStrip);
        // event-level background selection: the cluster multiplicity of the active layers is dominated by
        // background, since only about one cluster per disk can belong to the track being aligned
        int nCluEvt = 0;
        for (int L : layers) for (Cluster c : clusters[L - 1]) if (passCluster(c)) nCluEvt++;
        if (nCluEvt < evtMinClusters || nCluEvt > evtMaxClusters) { nEvtCluCut++; return; }
        nCluSum += nCluEvt; nCluEvents++;
        for (Track t : ev.tracks()) {
            nTracks++;
            if (!passTrack(t)) continue;
            nTracksPass++;
            int sec = (t.sector >= 1 && t.sector <= 6) ? t.sector : 0;
            double qp = t.p > 0 ? t.q / t.p : 0;
            // candidate measurements per layer
            List<List<Meas>> cand = new ArrayList<>();
            for (int L : layers) {
                nAttempt[L]++;
                Track.State s = t.states.get(L);
                if (s == null || Math.abs(s.cz) < 1e-6) { nNoState[L]++; continue; }
                TrackLine line = TrackLine.fromPointDir(zRef, s.x, s.y, s.z, s.cx, s.cy, s.cz);
                applySectorCorrection(line, sec, qp);
                FmtGeometry.Frame f = geom.frame(L);
                Point3D loc = f.local(line);
                if (loc == null) { nNoState[L]++; continue; }
                double lx = loc.x(), ly = loc.y();
                double r = Math.hypot(lx, ly);
                if (scan != null) {
                    boolean inAcc = !(r < rMin || r > rMax);
                    // the prediction of this layer against the clusters of EVERY layer, so that a
                    // layer whose clusters follow another layer's prediction shows up
                    for (int Lc : layers) {
                        for (Cluster c : clusters[Lc - 1]) {
                            double d = Math.abs(c.centroid - ly);
                            if (d > scanWindow) continue;
                            scan.printf(Locale.US, "%d,%d,%.4f,%.4f,%.4f,%d,%d,%d,%.1f,%.1f,%.3f,%d,%d,%d,%d,%d%n",
                                    L, Lc, (c.centroid - ly) * 10., lx, ly, c.region, c.seedStrip, c.size,
                                    c.energy, c.time, t.p, sec, inAcc ? 1 : 0, c.trackIndex, t.id, t.q);
                        }
                    }
                }
                {
                    if (edgeHist == null) edgeHist = new long[2][nOutAcc.length][EDGE_BINS.length + 1];
                    double dIn = (r - rMin) * 10., dOut = (rMax - r) * 10.;
                    double dEdge = Math.min(dIn, dOut);
                    int bi = 0; while (bi < EDGE_BINS.length && dEdge >= EDGE_BINS[bi]) bi++;
                    edgeHist[dIn <= dOut ? 0 : 1][L][bi]++;
                }
                if (r < (secondPass ? rMin - pass1Relax : rMin) || r > (secondPass ? rMax + pass1Relax : rMax)) { nOutAcc[L]++; continue; }
                final double xm = secondPass ? xMargin + pass1Relax : xMargin;
                List<Meas> cl = new ArrayList<>();
                for (Cluster c : clusters[L - 1]) {
                    if (!passCluster(c)) continue;
                    if (c.region == 1 && lx > xm) continue;
                    if (c.region == 3 && lx < -xm) continue;
                    double d = Math.abs(c.centroid - ly);
                    if (d > window) continue;
                    Meas m = new Meas();
                    m.layer = L; m.clu = c; m.lx = lx; m.ly = ly; m.line = line;
                    m.resid = (c.centroid - ly) * 10.;
                    double sig = useBankError && c.centroidError > 0 ? c.centroidError * 10. : sigmaMeasMm;
                    m.sigma = sig * (1 + sigmaSizeScale * (c.size - 1));
                    m.dl = geom.localDerivatives(L, derivLine(t, L, line, sec, qp));
                    m.dg = null; m.g = null;
                    cl.add(m);
                }
                if (cl.isEmpty()) { nNoCand[L]++; continue; }
                cl.sort((a, b) -> Double.compare(Math.abs(a.resid), Math.abs(b.resid)));
                if (cl.size() > 1) cl.get(0).d2 = Math.abs(cl.get(1).resid);
                if (cl.size() > maxCand) cl = new ArrayList<>(cl.subList(0, maxCand));
                if (!bestFit) {
                    if (unique && cl.size() > 1 && (Math.abs(cl.get(1).resid) - Math.abs(cl.get(0).resid)) < ambigGap * 10) { nAmbig[L]++; continue; }
                    cl = new ArrayList<>(cl.subList(0, 1));
                }
                cand.add(cl);
            }
            if (cand.size() < minLayers) { nFewLayers++; continue; }
            // choose the cluster combination with the best local fit
            List<Meas> best = null; double bestChi2 = Double.POSITIVE_INFINITY, secondChi2 = Double.POSITIVE_INFINITY;
            int nComb = 1; for (List<Meas> cl : cand) nComb *= cl.size();
            int[] idx = new int[cand.size()];
            for (int c = 0; c < nComb; c++) {
                int rem = c;
                List<Meas> combo = new ArrayList<>(cand.size());
                for (int i = 0; i < cand.size(); i++) { idx[i] = rem % cand.get(i).size(); rem /= cand.get(i).size(); combo.add(cand.get(i).get(idx[i])); }
                double chi2 = fitChi2(combo, t, null);
                if (chi2 < bestChi2) { secondChi2 = bestChi2; bestChi2 = chi2; best = combo; }
                else if (chi2 < secondChi2) secondChi2 = chi2;
            }
            if (best == null) continue;
            if (bestFit && nComb > 1 && (secondChi2 - bestChi2) < ambigDeltaChi2) { nAmbigTrack++; for (Meas m : best) nAmbig[m.layer]++; continue; }
            double[] pulls = new double[best.size()];
            double chi2 = fitChi2(best, t, pulls);
            int ndf = Math.max(1, best.size());
            int hb = (int) (chi2 / ndf * 4); if (hb >= 0 && hb < 200) hChi2[hb]++;
            if (chi2 / ndf > maxChi2ndf) { nChi2Cut++; continue; }
            double[] aFit = null;
            if (secondPass) {
                // acceptance on the line fitted through the FMT hits, not on the reference line
                aFit = localSolution(best, t);
                List<Meas> kept = new ArrayList<>(best.size());
                for (Meas m : best) {
                    Point3D lc = geom.frame(m.layer).local(fitLine(m.line, aFit));
                    double rf = lc == null ? Double.NaN : Math.hypot(lc.x(), lc.y());
                    boolean in = lc != null && rf >= rMin && rf <= rMax
                            && !(m.clu.region == 1 && lc.x() > xMargin) && !(m.clu.region == 3 && lc.x() < -xMargin);
                    if (in) kept.add(m); else nPass2Drop[m.layer]++;
                }
                if (kept.size() < minLayers) { nPass2Track++; continue; }
                if (kept.size() != best.size()) {
                    best = kept;
                    aFit = localSolution(best, t);
                    pulls = new double[best.size()];
                    chi2 = fitChi2(best, t, pulls);
                }
            }
            for (int i = 0; i < best.size(); i++) { best.get(i).pull = pulls[i]; nMatch[best.get(i).layer]++; }
            // ---- write the Millepede record ----
            double sPos = sigmaPos(t.p), sSlp = sigmaSlope(t.p);
            double[][] pcCal = priorCovOf(t);
            if (nLocal == 4 && pcCal != null && calib.size() < 400000) {
                for (Meas m : best) {
                    double q = 0, qd = 0;
                    for (int a = 0; a < 4; a++) {
                        qd += m.dl[a] * m.dl[a] * (a < 2 ? sPos * sPos : sSlp * sSlp);
                        for (int b = 0; b < 4; b++) q += m.dl[a] * pcCal[a][b] * m.dl[b];
                    }
                    calib.add(new float[]{(float) (m.resid * m.resid), (float) (m.sigma * m.sigma), (float) q, (float) qd});
                }
            }
            for (Meas m : best) {
                Track.State s = t.states.get(m.layer);
                TrackLine line = TrackLine.fromPointDir(zRef, s.x, s.y, s.z, s.cx, s.cy, s.cz);
                applySectorCorrection(line, sec, qp);
                // two-pass mode: residual, local and global derivatives on the line fitted through the FMT hits
                TrackLine lineRec = secondPass ? fitLine(m.line, aFit) : derivLine(t, m.layer, line, sec, qp);
                double[] dlRec = secondPass ? geom.localDerivatives(m.layer, lineRec) : m.dl;
                double residRec = m.resid;
                if (secondPass) { Point3D lf = geom.frame(m.layer).local(lineRec); if (lf != null) residRec = (m.clu.centroid - lf.y()) * 10.; }
                m.dg = geom.globalDerivatives(m.layer, lineRec);
                m.g = geom.frame(m.layer).global(line);
                float[] dl = new float[nLocal];
                for (int i = 0; i < nLocal; i++) dl[i] = (float) dlRec[i];
                List<Float> dgl = new ArrayList<>(); List<Integer> lab = new ArrayList<>();
                for (int k = 0; k < 6; k++) if (writeParam[k]) { dgl.add((float) m.dg[k]); lab.add(label(m.layer, k)); }
                if (nuisSector && sec > 0) {
                    dgl.add((float) dlRec[0]); lab.add(sectorLabel(sec, 0));
                    dgl.add((float) dlRec[1]); lab.add(sectorLabel(sec, 1));
                    if (nuisSectorQP) {
                        dgl.add((float) (dlRec[0] * qp)); lab.add(sectorQPLabel(sec, 0));
                        dgl.add((float) (dlRec[1] * qp)); lab.add(sectorQPLabel(sec, 1));
                    }
                    // slope-proportional (z-scale like) and azimuthal-rotation like track systematics
                    if (nuisSectorScale) { dgl.add((float) (dlRec[0] * lineRec.sx + dlRec[1] * lineRec.sy)); lab.add(sectorScaleLabel(sec)); }
                    if (nuisSectorRot)   { dgl.add((float) (0.01 * 10. * (-lineRec.yr * dlRec[0] + lineRec.xr * dlRec[1]))); lab.add(sectorRotLabel(sec)); }
                }
                if (nuisShear) {
                    dgl.add((float) ((lineRec.xr * dlRec[0] - lineRec.yr * dlRec[1]) / 10.)); lab.add(SHEAR1_LABEL);
                    dgl.add((float) ((lineRec.yr * dlRec[0] + lineRec.xr * dlRec[1]) / 10.)); lab.add(SHEAR2_LABEL);
                }
                float[] dg = new float[dgl.size()]; int[] lb = new int[dgl.size()];
                for (int i = 0; i < dg.length; i++) { dg[i] = dgl.get(i); lb[i] = lab.get(i); }
                double sigma = nLocal == 0 ? Math.hypot(m.sigma, sPos) : m.sigma;
                mille.mille(dl, dg, lb, (float) residRec, (float) sigma);
                // monitoring
                int L = m.layer;
                int b = (int) ((m.resid + HMAX) / (2 * HMAX) * NB);
                if (b >= 0 && b < NB) hist[L][b]++;
                if (Math.abs(m.resid) < 5.0) { sumR[L] += m.resid; sumR2[L] += m.resid * m.resid; nR[L]++; }
                if (csv != null && csvRows < csvMax) {
                    csvRows++;
                    csv.printf(Locale.US, "%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.3f,%.2f,%.2f,%d,%d,%d,%d,%.1f,%d,%d,%d,%.2f,%.3f,%d,%.3f,%.1f,%.2f%n",
                            ev.eventNumber() > 0 ? ev.eventNumber() : nEvents, ev.run(), L, m.resid, m.lx, m.ly, m.g.x(), m.g.y(), m.g.z(), t.p, t.theta(), t.phi(), t.sector, t.q, t.pid,
                            m.clu.size, m.clu.energy, m.clu.seedStrip, m.clu.region, best.size(), chi2, m.pull, t.fmtRefit ? 1 : 0, sigma, m.clu.time, m.d2);
                }
            }
            // priors on the local parameters: the reference track is a measurement of them
            double[][] pc = priorCovOf(t);
            if (pc != null) {
                // whitened prior: a^T C^-1 a = |L^-1 a|^2, one unit-sigma zero measurement per row of L^-1
                double[][] li = Cov.invertLower(Cov.cholesky(pc));
                for (int i = 0; i < nLocal; i++) {
                    float[] dl = new float[nLocal];
                    double mu = 0;   // measured value of the correction to the fitted line: minus the fitted correction
                    for (int j = 0; j < nLocal; j++) { dl[j] = (float) li[i][j]; if (secondPass) mu -= li[i][j] * aFit[j]; }
                    mille.mille(dl, new float[0], new int[0], (float) mu, 1f);
                }
            } else for (int i = 0; i < nLocal; i++) {
                float[] dl = new float[nLocal]; dl[i] = 1f;
                mille.mille(dl, new float[0], new int[0], secondPass ? (float) -aFit[i] : 0f, (float) (i < 2 ? sPos : sSlp));
            }
            mille.end();
            nRecords++; nMeasTot += best.size(); nByTorus[torusBin] += best.size();
        }
    }

    private double quantile(long[] h, double q) {
        long tot = 0; for (long v : h) tot += v;
        if (tot == 0) return Double.NaN;
        long target = (long) Math.ceil(q * tot); long acc = 0;
        for (int i = 0; i < NB; i++) { acc += h[i]; if (acc >= target) return -HMAX + (i + 0.5) * 2 * HMAX / NB; }
        return HMAX;
    }

    public String summary() {
        StringBuilder sb = new StringBuilder();
        sb.append(String.format(Locale.US, "events=%d tracks=%d tracksPassingCuts=%d fewLayers=%d ambiguous=%d chi2cut=%d milleRecords=%d measurements=%d%n",
                nEvents, nTracks, nTracksPass, nFewLayers, nAmbigTrack, nChi2Cut, nRecords, nMeasTot));
        sb.append(String.format(Locale.US, "local-fit chi2/ndf of written tracks: median=%.2f%n", quantileChi2(0.5)));
        if (nCluEvents > 0) sb.append(String.format(Locale.US,
                "FMT cluster multiplicity of the used events: mean=%.2f in layers %s (events cut on it: %d)%n",
                nCluSum / (double) nCluEvents, layers, nEvtCluCut));
        if (nByTorus[0] + nByTorus[1] > 0 && nByTorus[2] == 0) {
            long tot = nByTorus[0] + nByTorus[1];
            double imb = Math.abs(nByTorus[0] - nByTorus[1]) / (double) tot;
            sb.append(String.format(Locale.US,
                    "measurements by torus polarity: negative=%d (%.0f%%) positive=%d (%.0f%%)%n",
                    nByTorus[0], 100.0 * nByTorus[0] / tot, nByTorus[1], 100.0 * nByTorus[1] / tot));
            if (nByTorus[0] > 0 && nByTorus[1] > 0 && imb > 0.1) {
                sb.append(String.format(Locale.US,
                        "WARNING: the polarities are unbalanced, so about %.0f%% of the polarity-odd bias on dZ survives"
                        + " the average. Cap the longer sample with events.maxPerFile, or fit the polarities separately"
                        + " and combine them with scripts/average_align.py.%n", 100.0 * imb));
            }
        } else if (nByTorus[2] > 0) {
            sb.append(String.format(Locale.US, "measurements taken with the torus off: %d%n", nByTorus[2]));
        }
        if (priorCov) {
            sb.append(String.format(Locale.US, "DC covariance prior (TBCovMat or REC::CovMat): used for %d tracks, no covariance %d, failed or not positive definite %d (scale %.2f, floors %.2f mm %.2f mrad)%n",
                    nCovUsed, nCovMissing, nCovBad, covScale, covFloorXY, covFloorSlope));
            if (!covStats.isEmpty()) {
                int n = covStats.size();
                float[][] col = new float[5][n];
                for (int i = 0; i < n; i++) for (int k = 0; k < 5; k++) col[k][i] = covStats.get(i)[k];
                for (float[] c : col) java.util.Arrays.sort(c);
                if (calib.size() > 100) {
                    double x = calibratedScale(calib, 2);
                    boolean floors = covFloorXY != 0 || covFloorSlope != 0;
                    sb.append(String.format(Locale.US, "  prior calibration on %d matched hits (median of r^2/variance = 0.455 for a calibrated prior): "
                            + "multiply the covariance as used%s by %.2f, i.e. track.cov.scale -> %.3f%s; the diagonal prior would need a factor %.2f%n",
                            calib.size(), floors ? " (floors included)" : "", x, covScale * x,
                            floors ? String.format(Locale.US, ", track.cov.floorXY_mm -> %.3f, track.cov.floorSlope_mrad -> %.3f", covFloorXY * Math.sqrt(x), covFloorSlope * Math.sqrt(x)) : "",
                            calibratedScale(calib, 3)));
                }
                sb.append(String.format(Locale.US, "  median sigma(x0) %.2f mm (diag prior %.2f), sigma(tx) %.2f mrad (diag prior %.2f), corr(x0,tx) %+.2f [16%%,84%%: %+.2f, %+.2f]%n",
                        col[0][n / 2], col[3][n / 2], col[1][n / 2], col[4][n / 2], col[2][n / 2], col[2][(int) (0.16 * n)], col[2][(int) (0.84 * n)]));
            }
        }
        String[] cutNames = {"p", "ndf", "chi2", "vz", "theta", "charge", "pid", "sector", "fmtRefit"};
        StringBuilder cuts = new StringBuilder("tracks rejected by cut:");
        for (int i = 0; i < trackCut.length; i++) if (trackCut[i] > 0) cuts.append(String.format(Locale.US, " %s=%d", cutNames[i], trackCut[i]));
        sb.append(cuts).append('\n');
        sb.append(String.format(Locale.US, "%5s %9s %9s %9s %9s %9s %9s | %10s %10s %10s %8s %7s%n",
                "layer", "attempt", "noState", "outAcc", "noCand", "ambig", "match", "median[mm]", "sig68[mm]", "mean5[mm]", "rms5", "purity"));
        StringBuilder warn = new StringBuilder();
        for (int L : layers) {
            double med = quantile(hist[L], 0.5), q16 = quantile(hist[L], 0.16), q84 = quantile(hist[L], 0.84);
            double mean = nR[L] > 0 ? sumR[L] / nR[L] : Double.NaN;
            double rms = nR[L] > 0 ? Math.sqrt(Math.max(0, sumR2[L] / nR[L] - mean * mean)) : Double.NaN;
            // Purity estimate: excess of |r| < 1.5 mm over a flat background measured in a sideband.
            // The sideband has to scale with the matching window: a fixed 3-6 mm band is cut off once
            // the window is tighter than 6 mm, which counts only part of the background and inflates
            // the estimate (with a 4 mm window it reported 0.91 where the true value is 0.67).
            final double core = 1.5, wmm = window * 10;
            double sLo = Math.max(core + 0.5, 0.6 * wmm), sHi = Math.max(sLo, wmm);
            long nIn = 0, nSide = 0;
            for (int i = 0; i < NB; i++) {
                double r = Math.abs(-HMAX + (i + 0.5) * 2 * HMAX / NB);
                if (r < core) nIn += hist[L][i]; else if (r > sLo && r < sHi) nSide += hist[L][i];
            }
            double purity = (nIn > 0 && sHi - sLo > 0.25)
                    ? (nIn - nSide * core / (sHi - sLo)) / nIn : Double.NaN;
            sb.append(String.format(Locale.US, "%5d %9d %9d %9d %9d %9d %9d | %10.4f %10.4f %10.4f %8.4f %7.2f%n",
                    L, nAttempt[L], nNoState[L], nOutAcc[L], nNoCand[L], nAmbig[L], nMatch[L], med, (q84 - q16) / 2, mean, rms, purity));
            if (nIn > 100 && purity < 0.1) warn.append(String.format(Locale.US,
                    "WARNING: layer %d has no significant track-correlated peak (purity %.2f): dead/out-of-time layer or misaligned beyond the window; consider excluding it%n", L, purity));
        }
        if (edgeHist != null) {
            sb.append(String.format(Locale.US, "predicted hits by distance to the nearer radial acceptance edge (mm, + inside; rMin %.2f cm, rMax %.2f cm), before the cut:%n", rMin, rMax));
            for (int e = 0; e < 2; e++) {
                sb.append(e == 0 ? "  inner edge (rMin)\n" : "  outer edge (rMax)\n");
                sb.append("  layer     <-8   -8..-4   -4..-2    -2..0     0..2     2..4     4..8      >8\n");
                for (int L : layers) {
                    sb.append(String.format(Locale.US, "  %5d", L));
                    for (long c : edgeHist[e][L]) sb.append(String.format(Locale.US, " %8d", c));
                    sb.append('\n');
                }
            }
        }
        if (secondPass) {
            sb.append(String.format(Locale.US, "second pass: acceptance and derivatives on the fitted line (pass-1 acceptance widened by %.1f mm); measurements dropped by the fitted-line acceptance:", pass1Relax * 10));
            for (int L : layers) sb.append(String.format(Locale.US, " layer %d: %d", L, nPass2Drop[L]));
            sb.append(String.format(Locale.US, "; tracks dropped below %d layers: %d%n", minLayers, nPass2Track));
        }
        sb.append(warn);
        return sb.toString();
    }

    private double quantileChi2(double q) {
        long tot = 0; for (long v : hChi2) tot += v;
        if (tot == 0) return Double.NaN;
        long target = (long) Math.ceil(q * tot); long acc = 0;
        for (int i = 0; i < hChi2.length; i++) { acc += hChi2[i]; if (acc >= target) return (i + 0.5) / 4.; }
        return 50;
    }

    /** Writes the label table used by the steering generator and the result converter. */
    public void writeLabels(String fn, AlignmentConstants current) throws IOException {
        String[] names = {"dX", "dY", "dZ", "rotX", "rotY", "rotZ"};
        try (PrintWriter pw = new PrintWriter(fn)) {
            pw.println("# label layer param unit current_value angle_deg");
            for (int L : layers) {
                for (int k = 0; k < 6; k++) {
                    if (!writeParam[k]) continue;
                    pw.printf(Locale.US, "%d %d %s %s %.5f %.3f%n", label(L, k), L, names[k], AlignmentConstants.UNITS[k],
                            current.get(L, k), geom.angleDeg[L - 1] + current.get(L, 5));
                }
            }
            if (nuisSector) {
                for (int s = 1; s <= 6; s++) {
                    pw.printf(Locale.US, "%d %d secX mm %.5f 0%n", sectorLabel(s, 0), s, sectorOffset[s][0]);
                    pw.printf(Locale.US, "%d %d secY mm %.5f 0%n", sectorLabel(s, 1), s, sectorOffset[s][1]);
                    if (nuisSectorQP) {
                        pw.printf(Locale.US, "%d %d secQPX mmGeV %.5f 0%n", sectorQPLabel(s, 0), s, sectorOffset[s][2]);
                        pw.printf(Locale.US, "%d %d secQPY mmGeV %.5f 0%n", sectorQPLabel(s, 1), s, sectorOffset[s][3]);
                    }
                    if (nuisSectorScale) pw.printf(Locale.US, "%d %d secZ mm %.5f 0%n", sectorScaleLabel(s), s, sectorOffset[s][4]);
                    if (nuisSectorRot)   pw.printf(Locale.US, "%d %d secR 10mrad %.5f 0%n", sectorRotLabel(s), s, sectorOffset[s][5]);
                }
            }
            if (nuisShear) {
                pw.printf(Locale.US, "%d 0 shear1 mm/10cm %.5f 0%n", SHEAR1_LABEL, sectorOffset[0][6]);
                pw.printf(Locale.US, "%d 0 shear2 mm/10cm %.5f 0%n", SHEAR2_LABEL, sectorOffset[0][7]);
            }
        }
    }

    public void close() { if (csv != null) csv.close(); if (scan != null) scan.close(); }
    public long records() { return nRecords; }
}
