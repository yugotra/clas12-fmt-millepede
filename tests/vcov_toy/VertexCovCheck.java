import java.util.Arrays;
import java.util.Locale;
import java.util.Random;
import org.clas.fmt.mille.Swimmer;
import org.clas.fmt.mille.ToyEventProvider;
import org.clas.fmt.mille.Track;

/**
 * End-to-end check of Swimmer.lineCovariance (vertex covariance -> line covariance at the FMT plane).
 * For a set of tracks (sectors, angles, momenta, charges) a vertex covariance is built in the 25 degree tilted frame
 * (rank five, var(z) = sin^2(25) var(x_t)), vertex states are drawn from it, swum to the plane z = zRef with the
 * coatjava swimmer, and the empirical covariance of (x0, y0, tx, ty) is compared with lineCovariance. The
 * negative control drops the z row and column of the vertex covariance (the first prototype did this) and must be
 * seen to fail on at least one track, so the check has the power to find the omission. Run with run_check.sh.
 */
public class VertexCovCheck {
    static int failures = 0;
    static void check(boolean ok, String what) { System.out.println((ok ? "ok    " : "FAIL  ") + what); if (!ok) failures++; }

    public static void main(String[] args) {
        Swimmer sw = new Swimmer(null, Arrays.asList(1, 2, 3), "Symm_torus_r2501_phi16_z251_24Apr2018.dat",
                "Symm_solenoid_r601_phi1_z1201_13June2018.dat", 0.0);
        sw.ensureField(-1, -1);
        double sXt = 0.6, sYt = 0.6, sTh = 0.6e-3, sPh = 9.7e-3, sP = 0.006, zRef = 33.0;
        int[] sectors = {1, 3, 5, 2};
        double[] thetas = {12, 25, 18, 30}, ps = {3, 5, 4, 6};
        int[] qs = {-1, +1, -1, +1};
        int N = 40000;
        double worstVar = 0, worstCorr = 0, worstControl = 0;
        for (int k = 0; k < sectors.length; k++) {
            int sec = sectors[k]; double th = Math.toRadians(thetas[k]), p = ps[k], vz = -2.0;
            double ph = Math.toRadians((sec - 1) * 60. + 17.);
            double[][] c6 = ToyEventProvider.vertexCov(sec, p, sXt, sYt, sTh, sPh, sP);
            Track t = new Track(); t.q = qs[k]; t.p = p; t.vx = 0; t.vy = 0; t.vz = vz; t.sector = sec;
            t.px = p * Math.sin(th) * Math.cos(ph); t.py = p * Math.sin(th) * Math.sin(ph); t.pz = p * Math.cos(th);
            t.cov6 = c6;
            double[][] model = sw.lineCovariance(t, zRef);
            double[][] c5 = new double[6][6];
            for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) c5[i][j] = (i == 2 || j == 2) ? 0 : c6[i][j];
            t.cov6 = c5; double[][] noz = sw.lineCovariance(t, zRef); t.cov6 = c6;
            // Monte Carlo: tilted-frame draws mapped to the lab, swum with the same swimmer
            Random rnd = new Random(1000 + k);
            double psi = Math.toRadians((sec - 1) * 60.), c25 = Math.cos(Math.toRadians(25)), s25 = Math.sin(Math.toRadians(25));
            double[][] s = new double[4][4]; double[] m = new double[4]; double[][] all = new double[N][];
            int n = 0;
            for (int i = 0; i < N; i++) {
                double ex = sXt * rnd.nextGaussian(), ey = sYt * rnd.nextGaussian();
                double[] r = sw.swimToZ(Math.cos(psi) * c25 * ex - Math.sin(psi) * ey, Math.sin(psi) * c25 * ex + Math.cos(psi) * ey, vz - s25 * ex,
                        th + sTh * rnd.nextGaussian(), ph + sPh * rnd.nextGaussian(), p * (1 + sP * rnd.nextGaussian()), qs[k], zRef);
                if (r == null) continue;
                all[n++] = r; for (int a = 0; a < 4; a++) m[a] += r[a];
            }
            for (int a = 0; a < 4; a++) m[a] /= n;
            for (int i = 0; i < n; i++) for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) s[a][b] += (all[i][a] - m[a]) * (all[i][b] - m[b]) / (n - 1);
            double wv = 0, wc = 0, wz = 0;
            for (int a = 0; a < 4; a++) {
                wv = Math.max(wv, Math.abs(model[a][a] / s[a][a] - 1));
                wz = Math.max(wz, Math.abs(noz[a][a] / s[a][a] - 1));
                for (int b = a + 1; b < 4; b++) wc = Math.max(wc, Math.abs(model[a][b] / Math.sqrt(model[a][a] * model[b][b]) - s[a][b] / Math.sqrt(s[a][a] * s[b][b])));
            }
            System.out.printf(Locale.US, "track %d (sector %d, theta %.0f, p %.0f, q %+d): sigma(x0) model %.3f MC %.3f mm, sigma(tx) model %.4f MC %.4f mrad; worst variance deviation %.3f, worst correlation deviation %.3f; without the z row: %.3f%n",
                    k, sec, thetas[k], p, qs[k], Math.sqrt(model[0][0]), Math.sqrt(s[0][0]), Math.sqrt(model[2][2]), Math.sqrt(s[2][2]), wv, wc, wz);
            worstVar = Math.max(worstVar, wv); worstCorr = Math.max(worstCorr, wc); worstControl = Math.max(worstControl, wz);
        }
        check(worstVar < 0.05, String.format(Locale.US, "lineCovariance variances within 5 %% of the Monte Carlo (worst %.3f)", worstVar));
        check(worstCorr < 0.05, String.format(Locale.US, "lineCovariance correlations within 0.05 of the Monte Carlo (worst %.3f)", worstCorr));
        check(worstControl > 0.05, String.format(Locale.US, "negative control: dropping the z row is seen as a deviation of %.3f (> 0.05)", worstControl));
        System.out.println(failures == 0 ? "ALL OK" : failures + " FAILURES");
        System.exit(failures == 0 ? 0 : 1);
    }
}
