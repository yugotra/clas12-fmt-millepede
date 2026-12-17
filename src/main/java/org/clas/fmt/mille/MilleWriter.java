package org.clas.fmt.mille;

import java.util.Locale;
import java.io.Closeable;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;

/**
 * Writer of the Millepede-II "C binary" record format, byte-compatible with
 * the reference Mille.cc: each record is
 * <pre>
 *   int32  nWords = 2*(n+1)
 *   float  f[0..n]     (f[0]=0, then per measurement: residual, local derivs, sigma, global derivs)
 *   int32  i[0..n]     (i[0]=0, then 0, local indices 1..NLC, 0, global labels)
 * </pre>
 * in native (little-endian) byte order. Zero derivatives are skipped like Mille.cc does.
 */
public class MilleWriter implements Closeable {

    private static final int BUFSIZE = 20000;
    private final FileChannel ch;
    private final float[] bufF = new float[BUFSIZE];
    private final int[]   bufI = new int[BUFSIZE];
    private int pos = -1;
    private long nRecords = 0, nMeas = 0;
    private final PrintWriter text;   // optional human-readable dump of the first records
    private final long textMax;

    public MilleWriter(String file, String textDumpFile, long textMaxRecords) throws IOException {
        ch = new FileOutputStream(file).getChannel();
        text = textDumpFile == null ? null : new PrintWriter(textDumpFile);
        textMax = textMaxRecords;
    }

    private void newSet() { pos = 0; bufF[0] = 0f; bufI[0] = 0; }

    /** Add one measurement (same signature semantics as Mille::mille). */
    public void mille(float[] derLc, float[] derGl, int[] label, float rMeas, float sigma) {
        if (sigma <= 0) return;
        if (pos == -1) newSet();
        int nlc = derLc == null ? 0 : derLc.length;
        int ngl = derGl == null ? 0 : derGl.length;
        if (pos + nlc + ngl + 2 >= BUFSIZE) throw new IllegalStateException("Mille buffer too short");
        bufF[++pos] = rMeas; bufI[pos] = 0;
        for (int i = 0; i < nlc; i++) {
            if (derLc[i] != 0f) { bufF[++pos] = derLc[i]; bufI[pos] = i + 1; }
        }
        bufF[++pos] = sigma; bufI[pos] = 0;
        for (int i = 0; i < ngl; i++) {
            if (derGl[i] != 0f) {
                if (label[i] <= 0) throw new IllegalArgumentException("invalid Millepede label " + label[i]);
                bufF[++pos] = derGl[i]; bufI[pos] = label[i];
            }
        }
        nMeas++;
    }

    /** Discard the current record. */
    public void kill() { pos = -1; }

    /** Write the current record (one track). */
    public void end() throws IOException {
        if (pos > 0) {
            int nWords = (pos + 1) * 2;
            ByteBuffer bb = ByteBuffer.allocate(4 + 8 * (pos + 1)).order(ByteOrder.LITTLE_ENDIAN);
            bb.putInt(nWords);
            for (int i = 0; i <= pos; i++) bb.putFloat(bufF[i]);
            for (int i = 0; i <= pos; i++) bb.putInt(bufI[i]);
            bb.flip();
            while (bb.hasRemaining()) ch.write(bb);
            nRecords++;
            if (text != null && nRecords <= textMax) {
                text.println("record " + nRecords + " nWords=" + nWords);
                for (int i = 0; i <= pos; i++) text.printf(Locale.US, "  %12.6g %8d%n", bufF[i], bufI[i]);
            }
        }
        pos = -1;
    }

    public long records() { return nRecords; }
    public long measurements() { return nMeas; }

    @Override
    public void close() throws IOException {
        end();
        ch.close();
        if (text != null) text.close();
    }
}
