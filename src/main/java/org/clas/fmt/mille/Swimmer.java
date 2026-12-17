package org.clas.fmt.mille;

import java.util.Locale;
import cnuphys.magfield.MagneticFields;
import org.jlab.clas.swimtools.Swim;
import org.jlab.geom.prim.Vector3D;
import org.jlab.utils.CLASResources;

/**
 * Optional magnetic-field propagation of the reference track from its vertex
 * to each FMT layer plane, using the coatjava swimmer (same as the FMT
 * reconstruction engine). Field maps are read from $CLAS12DIR/etc/data/magfield.
 */
public class Swimmer {

    private final FmtGeometry geom;
    private final java.util.List<Integer> layers;
    private Swim swim;
    private boolean ready = false;
    private final String torusMap, solenoidMap;
    private final double solShift;

    public Swimmer(FmtGeometry geom, java.util.List<Integer> layers, String torusMap, String solenoidMap, double solShiftCm) {
        this.geom = geom;
        this.layers = layers;
        this.torusMap = torusMap;
        this.solenoidMap = solenoidMap;
        this.solShift = solShiftCm;
    }

    private static String loadedMaps = null;   // torus and solenoid map names loaded in this JVM
    private Double overrideSol = null, overrideTor = null;
    private double curSol = Double.NaN, curTor = Double.NaN;
    private int nFieldChanges = 0;

    /** Fixed solenoid and/or torus scales (null = follow the event); set before the first event. */
    public synchronized void setOverrides(Double solenoidScale, Double torusScale) {
        this.overrideSol = solenoidScale;
        this.overrideTor = torusScale;
    }

    /**
     * Apply the field scales of the current event (RUN::config). The maps are loaded on first use; afterwards the
     * scales are re-applied whenever they change, so that one job can mix files of both torus polarities. A no-op
     * when nothing changed.
     */
    public synchronized void ensureField(double solenoidScale, double torusScale) {
        double sol = overrideSol != null ? overrideSol : solenoidScale;
        double tor = overrideTor != null ? overrideTor : torusScale;
        if (ready && sol == curSol && tor == curTor) return;
        if (!ready) {
            // The maps are loaded once per JVM: a second call to initializeMagneticFields replaces the global field
            // objects, but the coatjava swim code keeps using the old ones, so later scale and shift changes would
            // silently not reach the swim. A second Swimmer therefore reuses the loaded maps (the field state is
            // global to the JVM, so a job should use one Swimmer).
            synchronized (Swimmer.class) {
                String key = torusMap + "|" + solenoidMap;
                if (loadedMaps == null) {
                    try {
                        String mapDir = CLASResources.getResourcePath("etc") + "/data/magfield";
                        MagneticFields.getInstance().initializeMagneticFields(mapDir, torusMap, solenoidMap);
                    } catch (Exception e) {
                        throw new RuntimeException("cannot initialise magnetic fields: " + e.getMessage(), e);
                    }
                    loadedMaps = key;
                } else if (!loadedMaps.equals(key)) {
                    throw new IllegalStateException("field maps " + loadedMaps + " are already loaded in this JVM; cannot load " + key);
                }
            }
        } else {
            nFieldChanges++;
        }
        // coatjava's setter marks the fields as loaded for code that checks that, but it is a once-per-JVM call: it
        // returns at once if anything has called it before. The scales are therefore always set on the field objects
        // below, which does not depend on it.
        org.jlab.clas.swimtools.Swimmer.setMagneticFieldsScales(sol, tor, solShift);
        MagneticFields mf = MagneticFields.getInstance();
        double torEff = tor == 0 ? 1e-6 : tor, solEff = sol == 0 ? 1e-6 : sol;   // coatjava's convention for a zero scale
        if (mf.getTorus() != null) mf.getTorus().setScaleFactor(torEff);
        if (mf.getSolenoid() != null) { mf.getSolenoid().setScaleFactor(solEff); mf.setSolenoidShift(solShift); }
        org.jlab.clas.swimtools.Swimmer.setSolScale(solEff);
        org.jlab.clas.swimtools.Swimmer.setTorScale(torEff);
        swim = new Swim();
        ready = true;
        curSol = sol; curTor = tor;
        System.out.printf(Locale.US, "[fmt-mille] swimmer %s: solenoid scale %.3f torus scale %.3f solenoid shift %.2f cm%n",
                nFieldChanges == 0 ? "ready" : "field scales changed", sol, tor, solShift);
    }

    /** Initialise the field maps with the run scales (kept for callers that set them once). */
    public synchronized void init(double solenoidScale, double torusScale) { ensureField(solenoidScale, torusScale); }

    public boolean isReady() { return ready; }

    /** Swim from (x, y, z) [cm] with angles [rad] and momentum [GeV] to the plane z = zPlane; returns x, y [mm], tx, ty [mrad], or null. */
    public double[] swimToZ(double x, double y, double z, double th, double ph, double p, int q, double zPlane) {
        double st = Math.sin(th);
        swim.SetSwimParameters(x, y, z, p * st * Math.cos(ph), p * st * Math.sin(ph), p * Math.cos(th), q);
        double[] r = swim.SwimToPlaneBoundary(zPlane, new Vector3D(0, 0, 1), 1);
        if (r == null || r[5] == 0) return null;
        return new double[]{r[0] * 10., r[1] * 10., r[3] / r[5] * 1000., r[4] / r[5] * 1000.};
    }

    /** Swim from the track vertex to every active layer plane and store the states. */
    public void fillStates(Track t) {
        if (!ready) throw new IllegalStateException("swimmer not initialised");
        if (t.p <= 0) return;
        for (int L : layers) {
            FmtGeometry.Frame f = geom.frame(L);
            // plane normal oriented along +z so that "upstream" means v.n < d
            Vector3D n = f.n.z() < 0 ? new Vector3D(-f.n.x(), -f.n.y(), -f.n.z()) : new Vector3D(f.n.x(), f.n.y(), f.n.z());
            double d = f.p.x() * n.x() + f.p.y() * n.y() + f.p.z() * n.z();
            double vd = t.vx * n.x() + t.vy * n.y() + t.vz * n.z();
            if (vd >= d) continue;     // vertex downstream of the plane
            swim.SetSwimParameters(t.vx, t.vy, t.vz, t.px, t.py, t.pz, t.q);
            double[] r = swim.SwimToPlaneBoundary(d, n, 1);
            if (r == null) continue;
            double pm = Math.sqrt(r[3] * r[3] + r[4] * r[4] + r[5] * r[5]);
            if (pm <= 0) continue;
            t.states.put(L, new Track.State(r[0], r[1], r[2], r[3] / pm, r[4] / pm, r[5] / pm));
        }
    }
}
