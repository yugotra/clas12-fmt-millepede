package org.clas.fmt.mille;

/**
 * Weighted linear least-squares fit of the local track parameters q (n = 0, 2 or 4)
 * to a set of 1-D measurements r_i = d_i . q with errors s_i, plus Gaussian
 * priors q_j = 0 +/- sp_j (the reference track). Used to rank cluster
 * combinations and to reject inconsistent tracks before writing Millepede records.
 */
public class LocalFit {
    public final int n;
    private final double[][] A;
    private final double[] b;
    private double chi2Const = 0;
    public double[] q;
    public double chi2;
    public int nMeas = 0;

    public LocalFit(int n, double[] priorSigma) {
        this.n = n;
        A = new double[n][n];
        b = new double[n];
        for (int j = 0; j < n; j++) A[j][j] = 1.0 / (priorSigma[j] * priorSigma[j]);
    }

    /** Full-covariance prior: q ~ N(0, priorCov), so A starts as the inverse covariance. */
    public LocalFit(int n, double[][] priorCov) {
        this.n = n;
        A = new double[n][n];
        b = new double[n];
        double[][] inv = Cov.invertSpd(priorCov);
        if (inv == null) throw new IllegalArgumentException("prior covariance is not positive definite");
        for (int i = 0; i < n; i++) System.arraycopy(inv[i], 0, A[i], 0, n);
    }

    public void add(double r, double[] d, double sigma) {
        double w = 1.0 / (sigma * sigma);
        for (int i = 0; i < n; i++) {
            b[i] += w * d[i] * r;
            for (int j = 0; j < n; j++) A[i][j] += w * d[i] * d[j];
        }
        chi2Const += w * r * r;
        nMeas++;
    }

    /** Solve the normal equations; returns chi2 (including the prior terms). */
    public double solve() {
        q = new double[n];
        if (n > 0) {
            double[][] M = new double[n][n + 1];
            for (int i = 0; i < n; i++) { System.arraycopy(A[i], 0, M[i], 0, n); M[i][n] = b[i]; }
            for (int c = 0; c < n; c++) {
                int piv = c;
                for (int r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
                double[] tmp = M[c]; M[c] = M[piv]; M[piv] = tmp;
                double p = M[c][c];
                if (Math.abs(p) < 1e-30) { chi2 = Double.POSITIVE_INFINITY; return chi2; }
                for (int r = 0; r < n; r++) {
                    if (r == c) continue;
                    double f = M[r][c] / p;
                    for (int k = c; k <= n; k++) M[r][k] -= f * M[c][k];
                }
            }
            for (int i = 0; i < n; i++) q[i] = M[i][n] / M[i][i];
        }
        // chi2 = r'Wr - 2 q'b + q'Aq  (A includes the priors)
        double qb = 0, qAq = 0;
        for (int i = 0; i < n; i++) {
            qb += q[i] * b[i];
            for (int j = 0; j < n; j++) qAq += q[i] * A[i][j] * q[j];
        }
        chi2 = chi2Const - 2 * qb + qAq;
        return chi2;
    }
}
