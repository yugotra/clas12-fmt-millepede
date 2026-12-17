import cnuphys.magfield.MagneticFields;
import java.util.Arrays;
import java.util.Locale;
import org.clas.fmt.mille.Swimmer;

/**
 * Field-switch check for Swimmer.ensureField (needs coatjava and its field maps; run with run_check.sh).
 * Cycles through (solenoid, torus) = (-1,-1) -> (-1,+1) -> (+1,+1) -> (-1,-1) in one JVM, after another caller has
 * already used coatjava's once-per-JVM scale setter, and checks that
 *  - the scale factors on the field objects follow every request,
 *  - a swim to the FMT plane (z = 30 cm) does not feel the torus sign but does feel the solenoid sign,
 *  - a swim into the torus region (z = 250 cm) feels the torus sign,
 *  - returning to the first setting reproduces the first result exactly.
 */
public class FieldSwitchCheck {
    static int failures = 0;

    static void check(boolean ok, String what) {
        System.out.println((ok ? "ok    " : "FAIL  ") + what);
        if (!ok) failures++;
    }

    static double dist(double[] a, double[] b) { return Math.hypot(Math.hypot(a[0] - b[0], a[1] - b[1]), Math.hypot(a[2] - b[2], a[3] - b[3])); }

    public static void main(String[] args) {
        // another caller has already used coatjava's setter, before any maps exist
        org.jlab.clas.swimtools.Swimmer.setMagneticFieldsScales(1.0, 1.0, 0.0);
        Swimmer sw = new Swimmer(null, Arrays.asList(1, 2, 3), "Symm_torus_r2501_phi16_z251_24Apr2018.dat",
                "Symm_solenoid_r601_phi1_z1201_13June2018.dat", 0.0);
        double th = Math.toRadians(20), ph = Math.toRadians(30), p = 4.0;
        double[][] req = {{-1, -1}, {-1, +1}, {+1, +1}, {-1, -1}};
        double[][] at30 = new double[4][], at250 = new double[4][];
        for (int i = 0; i < req.length; i++) {
            sw.ensureField(req[i][0], req[i][1]);
            MagneticFields mf = MagneticFields.getInstance();
            check(mf.getSolenoid().getScaleFactor() == req[i][0] && mf.getTorus().getScaleFactor() == req[i][1],
                    String.format(Locale.US, "step %d: field objects at solenoid %.0f torus %.0f (requested %.0f, %.0f)", i,
                            mf.getSolenoid().getScaleFactor(), mf.getTorus().getScaleFactor(), req[i][0], req[i][1]));
            at30[i] = sw.swimToZ(0, 0, -2, th, ph, p, -1, 30.0);
            at250[i] = sw.swimToZ(0, 0, -2, th, ph, p, -1, 250.0);
            check(at30[i] != null && at250[i] != null, "step " + i + ": swims succeed");
        }
        check(dist(at30[0], at30[1]) < 1e-3, String.format(Locale.US, "torus flip at z=30 cm changes the swim by %.2e (< 1e-3 mm/mrad)", dist(at30[0], at30[1])));
        check(dist(at250[0], at250[1]) > 0.1, String.format(Locale.US, "torus flip at z=250 cm changes the swim by %.3f (> 0.1)", dist(at250[0], at250[1])));
        check(dist(at30[1], at30[2]) > 0.01, String.format(Locale.US, "solenoid flip at z=30 cm changes the swim by %.3f (> 0.01)", dist(at30[1], at30[2])));
        check(dist(at30[0], at30[3]) < 1e-9 && dist(at250[0], at250[3]) < 1e-9, "returning to (-1,-1) reproduces the first swims");
        System.out.println(failures == 0 ? "ALL OK" : failures + " FAILURES");
        System.exit(failures == 0 ? 0 : 1);
    }
}
