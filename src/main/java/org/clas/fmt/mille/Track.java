package org.clas.fmt.mille;

import java.util.HashMap;
import java.util.Map;

/** A reference track (from the DC) with its state at every FMT layer it reaches. */
public class Track {
    public int index = -1;          // row in the tracking bank
    public int id = -1;             // track id (TBTracks) or pindex (REC)
    public int sector = 0;
    public int q = 0;
    public int pid = 0;
    public int status = 0;
    public double p = 0, px = 0, py = 0, pz = 0;
    public double vx = 0, vy = 0, vz = 0;
    public double chi2 = 0;
    public int ndf = 0;
    public boolean fmtRefit = false;   // true if reconstruction refitted this track with FMT clusters
    /** TimeBasedTrkg::TBCovMat: covariance of (x, y, z, theta, phi, p) at the vertex, lab frame (cm, rad, GeV); null if absent. */
    public double[][] cov6 = null;
    /** Prior covariance of the local line parameters (x0, y0 [mm], tx, ty [mrad]) at zRef, derived from cov6; null if unavailable. */
    public double[][] priorCov4 = null;
    public boolean priorCovTried = false;
    /** Claimed covariance of (x0, y0 [mm], tx, ty [mrad]) supplied directly by the toy; replaces cov6 plus the swim when set. */
    public double[][] toyCov = null;

    /** State at each FMT layer: lab position (cm) and unit direction. */
    public static class State {
        public final double x, y, z, cx, cy, cz;
        public State(double x, double y, double z, double cx, double cy, double cz) {
            this.x = x; this.y = y; this.z = z; this.cx = cx; this.cy = cy; this.cz = cz;
        }
    }

    public final Map<Integer, State> states = new HashMap<>();

    /** Toy experiments only: states of the line at which the local and global derivatives are evaluated (null = the
     *  reference states above). The prediction and the residual always come from the reference states. */
    public Map<Integer, State> derivStates = null;

    public double theta() { return Math.toDegrees(Math.acos(pz / p)); }
    public double phi()   { return Math.toDegrees(Math.atan2(py, px)); }
}
