package org.clas.fmt.mille;

/** Small dense-matrix helpers for the track-prior covariance (n <= 6). */
public final class Cov {
    private Cov() {}

    public static double[][] mul(double[][] a, double[][] b) {
        int n = a.length, m = b[0].length, k = b.length;
        double[][] c = new double[n][m];
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) { double s = 0; for (int l = 0; l < k; l++) s += a[i][l] * b[l][j]; c[i][j] = s; }
        return c;
    }

    public static double[][] transpose(double[][] a) {
        double[][] t = new double[a[0].length][a.length];
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[0].length; j++) t[j][i] = a[i][j];
        return t;
    }

    /** Lower-triangular Cholesky factor L with L L^T = c, or null if c is not positive definite. */
    public static double[][] cholesky(double[][] c) {
        int n = c.length;
        double[][] l = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                double s = c[i][j];
                for (int k = 0; k < j; k++) s -= l[i][k] * l[j][k];
                if (i == j) { if (!(s > 0) || Double.isNaN(s)) return null; l[i][i] = Math.sqrt(s); }
                else l[i][j] = s / l[j][j];
            }
        }
        return l;
    }

    /** Inverse of the lower-triangular matrix l. */
    public static double[][] invertLower(double[][] l) {
        int n = l.length;
        double[][] inv = new double[n][n];
        for (int i = 0; i < n; i++) {
            inv[i][i] = 1.0 / l[i][i];
            for (int j = 0; j < i; j++) {
                double s = 0;
                for (int k = j; k < i; k++) s += l[i][k] * inv[k][j];
                inv[i][j] = -s / l[i][i];
            }
        }
        return inv;
    }

    /** Inverse of a symmetric positive-definite matrix, or null. */
    public static double[][] invertSpd(double[][] c) {
        double[][] l = cholesky(c);
        if (l == null) return null;
        double[][] li = invertLower(l);
        return mul(transpose(li), li);
    }
}
