package org.clas.fmt.mille;

import java.util.Locale;
import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.io.PrintWriter;
import org.jlab.geom.base.ConstantProvider;

/**
 * Per-layer FMT alignment constants in CCDB units: deltaX, deltaY, deltaZ in mm
 * and rotX, rotY, rotZ in degrees, exactly as stored in /geometry/fmt/alignment.
 */
public class AlignmentConstants {

    public static final String[] NAMES = {"deltaX", "deltaY", "deltaZ", "rotX", "rotY", "rotZ"};
    public static final String[] UNITS = {"mm", "mm", "mm", "deg", "deg", "deg"};
    public static final int NPAR = 6;

    public final int nLayers;
    /** [layer-1][k] */
    public final double[][] v;

    public AlignmentConstants(int nLayers) {
        this.nLayers = nLayers;
        this.v = new double[nLayers][NPAR];
    }

    public AlignmentConstants copy() {
        AlignmentConstants c = new AlignmentConstants(nLayers);
        for (int i = 0; i < nLayers; i++) System.arraycopy(v[i], 0, c.v[i], 0, NPAR);
        return c;
    }

    public double get(int layer, int k) { return v[layer - 1][k]; }
    public void   set(int layer, int k, double val) { v[layer - 1][k] = val; }
    public void   add(int layer, int k, double d) { v[layer - 1][k] += d; }

    public static AlignmentConstants fromProvider(ConstantProvider cp, int nLayers) {
        AlignmentConstants a = new AlignmentConstants(nLayers);
        for (int i = 0; i < nLayers; i++) {
            for (int k = 0; k < NPAR; k++) {
                a.v[i][k] = cp.getDouble("/geometry/fmt/alignment/" + NAMES[k], i);
            }
        }
        return a;
    }

    /**
     * Reads a CCDB-style text table: "sector layer component deltaX deltaY deltaZ rotX rotY rotZ",
     * one line per layer, '#' comments allowed. Layers missing from the file stay at zero.
     */
    public static AlignmentConstants fromFile(String fn, int nLayers) throws IOException {
        AlignmentConstants a = new AlignmentConstants(nLayers);
        try (BufferedReader br = new BufferedReader(new FileReader(fn))) {
            String line;
            while ((line = br.readLine()) != null) {
                String s = line.trim();
                if (s.isEmpty() || s.startsWith("#") || s.startsWith("!")) continue;
                String[] t = s.split("\\s+");
                if (t.length < 9) continue;
                int layer = Integer.parseInt(t[1]);
                if (layer < 1 || layer > nLayers) continue;
                for (int k = 0; k < NPAR; k++) a.v[layer - 1][k] = Double.parseDouble(t[3 + k]);
            }
        }
        return a;
    }

    public void write(String fn, String comment) throws IOException {
        try (PrintWriter pw = new PrintWriter(fn)) {
            pw.println("# " + comment);
            pw.println("# sector layer component deltaX[mm] deltaY[mm] deltaZ[mm] rotX[deg] rotY[deg] rotZ[deg]");
            for (int i = 0; i < nLayers; i++) {
                pw.printf(Locale.US, "0 %d 0 %.4f %.4f %.4f %.4f %.4f %.4f%n", i + 1,
                        v[i][0], v[i][1], v[i][2], v[i][3], v[i][4], v[i][5]);
            }
        }
    }

    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder();
        sb.append(String.format(Locale.US, "%5s %9s %9s %9s %9s %9s %9s%n", "layer", "dX[mm]", "dY[mm]", "dZ[mm]", "rX[deg]", "rY[deg]", "rZ[deg]"));
        for (int i = 0; i < nLayers; i++) {
            sb.append(String.format(Locale.US, "%5d %9.4f %9.4f %9.4f %9.4f %9.4f %9.4f%n", i + 1,
                    v[i][0], v[i][1], v[i][2], v[i][3], v[i][4], v[i][5]));
        }
        return sb.toString();
    }
}
