package org.clas.fmt.mille;

import java.util.Locale;
import org.jlab.geom.base.ConstantProvider;
import org.jlab.geom.prim.Point3D;
import org.jlab.geom.prim.Transformation3D;
import org.jlab.geom.prim.Vector3D;

/**
 * FMT disk geometry reproducing exactly the coatjava FMTFactory conventions:
 * <pre>
 *   local -> global :  Ry(180 deg) . Rz(angle + rotZ) . Ry(rotY) . Rx(rotX) . T(deltaX, deltaY, Z + deltaZ + hDrift/2)
 * </pre>
 * Strips lie along local x at constant local y; the FMT::Clusters centroid is the
 * local y coordinate in cm. All internal lengths are cm, angles in radians, while
 * the alignment constants are kept in CCDB units (mm, degrees).
 *
 * Besides the nominal frame of every layer, the class holds frames with each of
 * the six alignment parameters perturbed by +/- eps, used for the numerical
 * derivatives d(localY)/d(parameter) that Millepede needs.
 */
public class FmtGeometry {

    public static final double EPS_TRANS_MM = 0.1;   // step for dX,dY,dZ derivatives
    public static final double EPS_ROT_DEG  = 0.05;  // step for rotX,rotY,rotZ derivatives

    public final int nLayers;
    public final double pitch;       // cm
    public final double hDrift;      // cm
    public final double beamHole;    // cm  (R_min)
    public final double rMax;        // cm
    public final int nStrips, nHalfStrips;
    public final double[] z0;        // cm, nominal (fmt_layer_noshim Z)
    public final double[] angleDeg;  // nominal strip angle

    private AlignmentConstants align;
    private Frame[] nominal;
    private Frame[][][] perturbed;   // [layer-1][param][0:-eps,1:+eps]

    /** A layer coordinate frame: the transformations plus the plane through the layer. */
    public static class Frame {
        public final Transformation3D toGlobal, toLocal;
        public final Point3D  p;   // a point of the plane (local origin) in the lab
        public final Vector3D n;   // plane normal in the lab
        public final double zc;    // lab z of the local origin

        Frame(Transformation3D t) {
            toGlobal = t;
            toLocal  = new Transformation3D(t).inverse();
            p = new Point3D(0, 0, 0);
            Point3D q = new Point3D(0, 0, 1);
            toGlobal.apply(p);
            toGlobal.apply(q);
            n = new Vector3D(q.x() - p.x(), q.y() - p.y(), q.z() - p.z());
            n.unit();
            zc = p.z();
        }

        /** Intersection of the line with the layer plane, in local coordinates (cm). */
        public Point3D local(TrackLine l) {
            Point3D  x0 = l.point();
            Vector3D d  = l.dir();
            double dn = d.dot(n);
            if (Math.abs(dn) < 1e-9) return null;
            double t = ((p.x() - x0.x()) * n.x() + (p.y() - x0.y()) * n.y() + (p.z() - x0.z()) * n.z()) / dn;
            Point3D g = new Point3D(x0.x() + t * d.x(), x0.y() + t * d.y(), x0.z() + t * d.z());
            toLocal.apply(g);
            return g;
        }

        public double localY(TrackLine l) {
            Point3D q = local(l);
            return q == null ? Double.NaN : q.y();
        }

        /** Global position of the intersection (cm). */
        public Point3D global(TrackLine l) {
            Point3D  x0 = l.point();
            Vector3D d  = l.dir();
            double dn = d.dot(n);
            double t = ((p.x() - x0.x()) * n.x() + (p.y() - x0.y()) * n.y() + (p.z() - x0.z()) * n.z()) / dn;
            return new Point3D(x0.x() + t * d.x(), x0.y() + t * d.y(), x0.z() + t * d.z());
        }
    }

    public FmtGeometry(int nLayers, double pitchMm, double hDriftMm, double rMinMm, int nStrips, int nHalfStrips,
                       double[] zMm, double[] angleDeg) {
        this.nLayers = nLayers;
        this.pitch = pitchMm / 10.;
        this.hDrift = hDriftMm / 10.;
        this.beamHole = rMinMm / 10.;
        this.nStrips = nStrips;
        this.nHalfStrips = nHalfStrips;
        int nSideStrips = (nStrips - 2 * nHalfStrips) / 2;
        this.rMax = pitch * (nHalfStrips + 2 * nSideStrips) / 2.;
        this.z0 = new double[nLayers];
        this.angleDeg = new double[nLayers];
        for (int i = 0; i < nLayers; i++) { z0[i] = zMm[i] / 10.; this.angleDeg[i] = angleDeg[i]; }
        setAlignment(new AlignmentConstants(nLayers));
    }

    /** Nominal geometry from the CCDB tables fmt_global and fmt_layer_noshim (alignment applied separately). */
    public static FmtGeometry fromProvider(ConstantProvider cp) {
        int n = cp.length("/geometry/fmt/fmt_layer_noshim/Z");
        double[] z = new double[n], a = new double[n];
        for (int i = 0; i < n; i++) {
            z[i] = cp.getDouble("/geometry/fmt/fmt_layer_noshim/Z", i);
            a[i] = cp.getDouble("/geometry/fmt/fmt_layer_noshim/Angle", i);
        }
        return new FmtGeometry(n,
                cp.getDouble("/geometry/fmt/fmt_global/Pitch", 0),
                cp.getDouble("/geometry/fmt/fmt_global/hDrift", 0),
                cp.getDouble("/geometry/fmt/fmt_global/R_min", 0),
                cp.getInteger("/geometry/fmt/fmt_global/N_strip", 0),
                cp.getInteger("/geometry/fmt/fmt_global/N_halfstr", 0),
                z, a);
    }

    public AlignmentConstants alignment() { return align; }

    /** Same nominal geometry with different alignment constants (e.g. a toy truth). */
    public FmtGeometry withAlignment(AlignmentConstants a) {
        double[] zMm = new double[nLayers], ang = new double[nLayers];
        for (int i = 0; i < nLayers; i++) { zMm[i] = z0[i] * 10.; ang[i] = angleDeg[i]; }
        FmtGeometry g = new FmtGeometry(nLayers, pitch * 10., hDrift * 10., beamHole * 10., nStrips, nHalfStrips, zMm, ang);
        g.setAlignment(a);
        return g;
    }

    /** Installs alignment constants and rebuilds nominal and perturbed frames. */
    public final void setAlignment(AlignmentConstants a) {
        this.align = a.copy();
        nominal = new Frame[nLayers];
        perturbed = new Frame[nLayers][AlignmentConstants.NPAR][2];
        for (int L = 1; L <= nLayers; L++) {
            nominal[L - 1] = buildFrame(L, align);
            for (int k = 0; k < AlignmentConstants.NPAR; k++) {
                double eps = k < 3 ? EPS_TRANS_MM : EPS_ROT_DEG;
                AlignmentConstants m = align.copy(); m.add(L, k, -eps);
                AlignmentConstants p = align.copy(); p.add(L, k, +eps);
                perturbed[L - 1][k][0] = buildFrame(L, m);
                perturbed[L - 1][k][1] = buildFrame(L, p);
            }
        }
    }

    /** The coatjava FMTFactory transformation for one layer. */
    public Frame buildFrame(int layer, AlignmentConstants a) {
        int i = layer - 1;
        double dX = a.get(layer, 0) / 10., dY = a.get(layer, 1) / 10., dZ = a.get(layer, 2) / 10.;
        double rX = Math.toRadians(a.get(layer, 3)), rY = Math.toRadians(a.get(layer, 4)), rZ = Math.toRadians(a.get(layer, 5));
        Transformation3D t = new Transformation3D();
        t.rotateY(Math.toRadians(180));
        t.rotateZ(Math.toRadians(angleDeg[i]) + rZ);
        t.rotateY(rY);
        t.rotateX(rX);
        t.translateXYZ(dX, dY, z0[i] + dZ + hDrift / 2.);
        return new Frame(t);
    }

    public Frame frame(int layer) { return nominal[layer - 1]; }

    /**
     * d(localY)/d(alignment parameter k) for the given track line, in mm per
     * CCDB unit (mm for translations, degrees for rotations). Central differences
     * on the perturbed frames.
     */
    public double[] globalDerivatives(int layer, TrackLine l) {
        double[] d = new double[AlignmentConstants.NPAR];
        for (int k = 0; k < AlignmentConstants.NPAR; k++) {
            double eps = k < 3 ? EPS_TRANS_MM : EPS_ROT_DEG;
            double ym = perturbed[layer - 1][k][0].localY(l);
            double yp = perturbed[layer - 1][k][1].localY(l);
            d[k] = 10. * (yp - ym) / (2 * eps);
        }
        return d;
    }

    /**
     * d(localY)/d(local track parameter) for local parameters
     * (delta xr [mm], delta yr [mm], delta sx [mrad], delta sy [mrad]) at the line's zRef.
     * Result in mm per unit of the local parameter.
     */
    public double[] localDerivatives(int layer, TrackLine l) {
        Frame f = nominal[layer - 1];
        double[] d = new double[4];
        double ePos = 0.01;    // cm  (= 0.1 mm)
        double eSlp = 1e-4;    // rad (= 0.1 mrad)
        TrackLine a = l.copy(), b = l.copy();
        a.xr -= ePos; b.xr += ePos; d[0] = 10. * (f.localY(b) - f.localY(a)) / (2 * ePos * 10.);
        a = l.copy(); b = l.copy();
        a.yr -= ePos; b.yr += ePos; d[1] = 10. * (f.localY(b) - f.localY(a)) / (2 * ePos * 10.);
        a = l.copy(); b = l.copy();
        a.sx -= eSlp; b.sx += eSlp; d[2] = 10. * (f.localY(b) - f.localY(a)) / (2 * eSlp * 1000.);
        a = l.copy(); b = l.copy();
        a.sy -= eSlp; b.sy += eSlp; d[3] = 10. * (f.localY(b) - f.localY(a)) / (2 * eSlp * 1000.);
        return d;
    }

    // ---- strip helpers (coatjava numbering: strip 1..nStrips, component i = strip-1) ----

    /** Local region of a strip: 1 = inner x<0 half strips, 2 = outer y<0, 3 = inner x>0 half strips, 4 = outer y>0. */
    public int region(int strip) {
        int i = strip - 1;
        int nSide = (nStrips - 2 * nHalfStrips) / 2;
        if (i < nHalfStrips) return 1;
        if (i < nHalfStrips + nSide) return 2;
        if (i < 2 * nHalfStrips + nSide) return 3;
        return 4;
    }

    /** Local y (cm) of the centre of a strip, as in FMTFactory.getStripLine. */
    public double stripLocalY(int strip) {
        int i = strip - 1;
        int half = nStrips / 2;
        if (i < half) return -rMax + (half - 1 - i + 0.5) * pitch;
        return rMax - (nStrips - 1 - i + 0.5) * pitch;
    }

    /** Mean z (cm) of the active layer planes, a convenient reference for the local track parameters. */
    public double meanPlaneZ(java.util.List<Integer> layers) {
        double s = 0; int n = 0;
        for (int L : layers) { s += nominal[L - 1].zc; n++; }
        return n > 0 ? s / n : 0;
    }

    public String describe() {
        StringBuilder sb = new StringBuilder();
        sb.append(String.format(Locale.US, "FMT geometry: %d layers, pitch=%.4f cm, hDrift=%.3f cm, Rmin=%.4f cm, Rmax=%.4f cm%n",
                nLayers, pitch, hDrift, beamHole, rMax));
        for (int L = 1; L <= nLayers; L++) {
            Frame f = nominal[L - 1];
            sb.append(String.format(Locale.US, "  L%d nominal z=%.4f cm angle=%.2f deg | plane centre (%.4f,%.4f,%.4f) normal (%.4f,%.4f,%.4f)%n",
                    L, z0[L - 1], angleDeg[L - 1], f.p.x(), f.p.y(), f.p.z(), f.n.x(), f.n.y(), f.n.z()));
        }
        sb.append("alignment constants used for the predictions:\n").append(align.toString());
        return sb.toString();
    }
}
