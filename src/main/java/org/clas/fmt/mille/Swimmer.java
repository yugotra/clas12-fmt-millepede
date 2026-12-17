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

    /** Initialise the field maps with the run scales (from RUN::config). Called once. */
    public synchronized void init(double solenoidScale, double torusScale) {
        if (ready) return;
        try {
            String mapDir = CLASResources.getResourcePath("etc") + "/data/magfield";
            MagneticFields.getInstance().initializeMagneticFields(mapDir, torusMap, solenoidMap);
        } catch (Exception e) {
            throw new RuntimeException("cannot initialise magnetic fields: " + e.getMessage(), e);
        }
        org.jlab.clas.swimtools.Swimmer.setMagneticFieldsScales(solenoidScale, torusScale, solShift);
        swim = new Swim();
        ready = true;
        System.out.printf(Locale.US, "[fmt-mille] swimmer ready: solenoid scale %.3f torus scale %.3f solenoid shift %.2f cm%n",
                solenoidScale, torusScale, solShift);
    }

    public boolean isReady() { return ready; }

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
