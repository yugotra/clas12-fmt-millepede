package org.clas.fmt.mille;

import org.jlab.geom.prim.Point3D;
import org.jlab.geom.prim.Vector3D;

/**
 * Straight line in the lab frame, parametrized at a reference plane z = zRef (cm):
 *   x(z) = xr + sx (z - zRef),  y(z) = yr + sy (z - zRef).
 * Near the FMT (a few cm of lever arm) the magnetic-field curvature of a
 * forward track is negligible, so the reference-track state at the FMT
 * (position + direction from the trajectory bank or from a swim) is
 * represented by this line.
 */
public class TrackLine {
    public final double zRef;
    public double xr, yr, sx, sy;

    public TrackLine(double zRef, double xr, double yr, double sx, double sy) {
        this.zRef = zRef; this.xr = xr; this.yr = yr; this.sx = sx; this.sy = sy;
    }

    /** Build from a point and a direction (need dz != 0). */
    public static TrackLine fromPointDir(double zRef, double x, double y, double z, double dx, double dy, double dz) {
        double sx = dx / dz, sy = dy / dz;
        return new TrackLine(zRef, x + sx * (zRef - z), y + sy * (zRef - z), sx, sy);
    }

    public TrackLine copy() { return new TrackLine(zRef, xr, yr, sx, sy); }

    public Point3D point() { return new Point3D(xr, yr, zRef); }

    public Vector3D dir() {
        Vector3D d = new Vector3D(sx, sy, 1.0);
        d.unit();
        return d;
    }

    public Point3D at(double z) { return new Point3D(xr + sx * (z - zRef), yr + sy * (z - zRef), z); }

    /** Polar angle of the direction in degrees. */
    public double thetaDeg() { return Math.toDegrees(Math.atan(Math.hypot(sx, sy))); }
    public double phiDeg()   { return Math.toDegrees(Math.atan2(sy, sx)); }
}
