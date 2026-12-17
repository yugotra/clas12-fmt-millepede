import java.util.Arrays;
import java.util.Locale;
import java.util.Random;
import org.clas.fmt.mille.Cov;
import org.clas.fmt.mille.Swimmer;
import org.clas.fmt.mille.ToyEventProvider;
import org.clas.fmt.mille.Track;

/**
 * Monte Carlo check of Swimmer.lineCovariance, the transport of the vertex covariance (x, y, z, theta, phi, p) to the
 * line parameters (x0, y0 [mm], tx, ty [mrad]) at the plane z = zRef. Opt-in (needs coatjava and its field maps; run
 * with run_check.sh); it is slow because it swims about a million tracks.
 *
 * For 12 tracks (all six sectors, theta 10-32 degrees, p 2.5-7 GeV, both charges) in each of the four combinations of
 * solenoid and torus sign, the vertex is perturbed N times with errors drawn in the 25 degree tilted sector frame (five
 * independent parameters; the lab 6x6 matrix is rank five, var(z) = sin^2(25) var(x_t)), mapped to the lab, and swum to
 * zRef with the coatjava swimmer. The sample covariance of the four line parameters is compared element by element with
 * lineCovariance (differences of covariances normalised by sqrt(C_aa C_bb), variances as relative deviations), and the
 * mean whitened chi2 of the deviations from the nominal swim must be 4. A negative control runs the transport with the z
 * row and column of the vertex covariance set to zero (what the first prototype did); the check must see it.
 *
 * The torus sign does not change the swim to the FMT plane (z about 33 cm is upstream of the torus), so the four field
 * combinations mainly test the solenoid sign. There is no multiple scattering or energy loss in this check: it tests
 * the covariance algebra and units of the transport, not the physics model behind TBCovMat.
 */
public class VertexCovCheck {
    static int failures = 0;
    static void check(boolean ok, String what) { System.out.println((ok ? "ok    " : "FAIL  ") + what); if (!ok) failures++; }

    static final double SXT = 0.6, SYT = 0.6, STH = 0.6e-3, SPH = 9.7e-3, SP = 0.006, ZREF = 33.0;
    static final int N = 20000;
    static final String TORUS = "Symm_torus_r2501_phi16_z251_24Apr2018.dat", SOL = "Symm_solenoid_r601_phi1_z1201_13June2018.dat";

    /** worst deviations of a model line covariance from the sample covariance s */
    static double[] compare(double[][] model, double[][] s) {
        double wv = 0, wc = 0;
        for (int a = 0; a < 4; a++) {
            wv = Math.max(wv, Math.abs(model[a][a] / s[a][a] - 1));
            for (int b = a + 1; b < 4; b++) wc = Math.max(wc, Math.abs(model[a][b] - s[a][b]) / Math.sqrt(model[a][a] * model[b][b]));
        }
        return new double[]{wv, wc};
    }

    public static void main(String[] args) {
        Swimmer sw = new Swimmer(null, Arrays.asList(1, 2, 3), TORUS, SOL, 0.0);
        double[][] fields = {{-1, -1}, {-1, +1}, {+1, +1}, {+1, -1}};
        double[] thetas = {10, 18, 25, 32}, ps = {2.5, 3.5, 5.0, 7.0};
        double worstVar = 0, worstCorr = 0, worstChi2 = 0, worstControl = 0;
        int cases = 0, controlSeen = 0;
        long t0 = System.currentTimeMillis();
        for (double[] f : fields) {
            sw.ensureField(f[0], f[1]);
            for (int k = 0; k < 12; k++) {
                int sec = 1 + k % 6, q = (k % 2 == 0) ? -1 : +1;
                double thD = thetas[k % 4], p = ps[(k / 3) % 4], th = Math.toRadians(thD), vz = -2.0 + 0.5 * (k % 3);
                double ph = Math.toRadians((sec - 1) * 60. + ((k * 37) % 41) - 20);
                double[][] c6 = ToyEventProvider.vertexCov(sec, p, SXT, SYT, STH, SPH, SP);
                Track t = new Track(); t.q = q; t.p = p; t.vx = 0; t.vy = 0; t.vz = vz; t.sector = sec;
                t.px = p * Math.sin(th) * Math.cos(ph); t.py = p * Math.sin(th) * Math.sin(ph); t.pz = p * Math.cos(th);
                t.cov6 = c6;
                double[][] model = sw.lineCovariance(t, ZREF);
                double[][] c5 = new double[6][6];
                for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) c5[i][j] = (i == 2 || j == 2) ? 0 : c6[i][j];
                t.cov6 = c5; double[][] noz = sw.lineCovariance(t, ZREF);
                double[] nom = sw.swimToZ(0, 0, vz, th, ph, p, q, ZREF);
                Random rnd = new Random(7919L * cases + 13);
                double psi = Math.toRadians((sec - 1) * 60.), c25 = Math.cos(Math.toRadians(25)), s25 = Math.sin(Math.toRadians(25));
                double[][] all = new double[N][]; double[] m = new double[4]; int n = 0;
                for (int i = 0; i < N; i++) {
                    double ex = SXT * rnd.nextGaussian(), ey = SYT * rnd.nextGaussian();
                    double[] r = sw.swimToZ(Math.cos(psi) * c25 * ex - Math.sin(psi) * ey, Math.sin(psi) * c25 * ex + Math.cos(psi) * ey, vz - s25 * ex,
                            th + STH * rnd.nextGaussian(), ph + SPH * rnd.nextGaussian(), p * (1 + SP * rnd.nextGaussian()), q, ZREF);
                    if (r == null) continue;
                    all[n++] = r; for (int a = 0; a < 4; a++) m[a] += r[a];
                }
                for (int a = 0; a < 4; a++) m[a] /= n;
                double[][] s = new double[4][4];
                for (int i = 0; i < n; i++) for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) s[a][b] += (all[i][a] - m[a]) * (all[i][b] - m[b]) / (n - 1);
                double[][] inv = Cov.invertSpd(model);
                double chi2 = 0;
                for (int i = 0; i < n; i++) {
                    double[] e = new double[4]; for (int a = 0; a < 4; a++) e[a] = all[i][a] - nom[a];
                    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) chi2 += e[a] * inv[a][b] * e[b];
                }
                chi2 /= n;
                double[] d = compare(model, s), dz = compare(noz, s);
                double ctl = Math.max(dz[0], dz[1]);
                if (ctl > 0.05) controlSeen++;
                worstVar = Math.max(worstVar, d[0]); worstCorr = Math.max(worstCorr, d[1]);
                worstChi2 = Math.max(worstChi2, Math.abs(chi2 - 4)); worstControl = Math.max(worstControl, ctl);
                System.out.printf(Locale.US, "case %2d: field (%+.0f,%+.0f) sector %d theta %2.0f p %.1f q %+d | sigma(x0) %.3f vs MC %.3f mm, sigma(ty) %.3f vs %.3f mrad | variance dev %.3f, element dev %.3f, chi2 %.3f | z row dropped: %.3f%n",
                        cases, f[0], f[1], sec, thD, p, q, Math.sqrt(model[0][0]), Math.sqrt(s[0][0]), Math.sqrt(model[3][3]), Math.sqrt(s[3][3]), d[0], d[1], chi2, ctl);
                cases++;
            }
        }
        System.out.printf(Locale.US, "%d cases, %d draws each, %.0f s%n", cases, N, (System.currentTimeMillis() - t0) / 1000.);
        check(worstVar < 0.05, String.format(Locale.US, "variances within 5 %% of the Monte Carlo in all %d cases (worst %.3f)", cases, worstVar));
        check(worstCorr < 0.05, String.format(Locale.US, "all off-diagonal elements within 0.05 of the Monte Carlo, normalised (worst %.3f)", worstCorr));
        check(worstChi2 < 0.1, String.format(Locale.US, "mean whitened chi2 within 0.1 of 4 in all cases (worst deviation %.3f)", worstChi2));
        check(controlSeen >= cases / 2, String.format(Locale.US, "negative control: dropping the z row is seen (> 0.05) in %d of %d cases, up to %.3f", controlSeen, cases, worstControl));
        System.out.println(failures == 0 ? "ALL OK" : failures + " FAILURES");
        System.exit(failures == 0 ? 0 : 1);
    }
}
