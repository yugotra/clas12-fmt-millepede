package org.clas.fmt.mille;

import java.util.Locale;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.List;
import org.jlab.detector.calib.utils.DatabaseConstantProvider;
import org.jlab.jnp.hipo4.data.Bank;
import org.jlab.jnp.hipo4.data.Event;
import org.jlab.jnp.hipo4.io.HipoReader;

/**
 * fmt-mille: produce the Millepede-II binary for the CLAS12 FMT alignment.
 *
 * usage: fmt-mille [-c config.properties] [--key=value ...] [-o outprefix] input.hipo [more.hipo ...]
 *        fmt-mille [-c config.properties] [--key=value ...] [-o outprefix] --toy N
 */
public class Main {

    public static void usage() {
        System.err.println("usage: fmt-mille [-c config.properties] [--key=value ...] [-o outprefix] input.hipo [...]");
        System.err.println("       fmt-mille [-c config.properties] [--key=value ...] [-o outprefix] --toy NEVENTS");
        System.exit(2);
    }

    public static void main(String[] args) throws Exception {
        Config cfg = new Config();
        List<String> files = new ArrayList<>();
        String outPrefix = "fmt";
        long toy = -1;
        for (int i = 0; i < args.length; i++) {
            String a = args[i];
            if (a.equals("-c")) cfg.loadFile(args[++i]);
            else if (a.equals("-o")) outPrefix = args[++i];
            else if (a.equals("--toy")) toy = Long.parseLong(args[++i]);
            else if (a.startsWith("--") && a.contains("=")) cfg.override(a);
            else if (a.equals("-h") || a.equals("--help")) usage();
            else files.add(a);
        }
        if (files.isEmpty() && toy < 0) usage();
        long t0 = System.currentTimeMillis();

        // ---- run number and geometry ----
        int run = cfg.getI("ccdb.run", 0);
        if (run == 0 && !files.isEmpty()) run = peekRun(files.get(0));
        String variation = cfg.get("ccdb.variation", "default");
        FmtGeometry geom;
        AlignmentConstants align;
        if (cfg.get("geom.source", "ccdb").equals("ccdb")) {
            System.out.println("[fmt-mille] loading FMT geometry from CCDB: run " + run + " variation " + variation);
            DatabaseConstantProvider cp = new DatabaseConstantProvider(run, variation);
            cp.loadTable("/geometry/fmt/fmt_global");
            cp.loadTable("/geometry/fmt/fmt_layer_noshim");
            cp.loadTable("/geometry/fmt/alignment");
            geom = FmtGeometry.fromProvider(cp);
            align = AlignmentConstants.fromProvider(cp, geom.nLayers);
            cp.disconnect();
        } else {
            List<Double> z = cfg.getDoubleList("geom.layerZ_mm", "293.197,305.097,316.997,330.897,342.797,354.697");
            List<Double> a = cfg.getDoubleList("geom.angle_deg", "-7.5,52.5,112.5,67.5,127.5,187.5");
            int n = Math.min(z.size(), a.size());
            double[] zz = new double[n], aa = new double[n];
            for (int i = 0; i < n; i++) { zz[i] = z.get(i); aa[i] = a.get(i); }
            geom = new FmtGeometry(n, cfg.getD("geom.pitch_mm", 0.525), cfg.getD("geom.hDrift_mm", 5.0), cfg.getD("geom.rMin_mm", 42.575),
                    cfg.getI("geom.nStrip", 1024), cfg.getI("geom.nHalfStrip", 320), zz, aa);
            align = new AlignmentConstants(n);
        }
        String alignFile = cfg.get("align.file", "");
        if (!alignFile.isEmpty()) {
            System.out.println("[fmt-mille] alignment constants overridden from " + alignFile);
            align = AlignmentConstants.fromFile(alignFile, geom.nLayers);
        }
        // optional injected misalignment (closure tests): prediction geometry = constants + injection
        AlignmentConstants injected = new AlignmentConstants(geom.nLayers);
        boolean anyInject = false;
        for (int L = 1; L <= geom.nLayers; L++) {
            if (!cfg.has("inject.L" + L)) continue;
            List<Double> off = cfg.getDoubleList("inject.L" + L, "0,0,0,0,0,0");
            for (int k = 0; k < Math.min(6, off.size()); k++) { injected.set(L, k, off.get(k)); align.add(L, k, off.get(k)); anyInject = true; }
        }
        if (anyInject) System.out.println("[fmt-mille] injected misalignment added to the prediction geometry:\n" + injected);
        geom.setAlignment(align);
        align.write(outPrefix + "_align_in.txt", "alignment constants used for the predictions (run " + run + ", variation " + variation + ")");

        List<Integer> layers = cfg.getIntList("geom.activeLayers", "1,2,3");
        System.out.println(geom.describe());
        System.out.println("[fmt-mille] active layers: " + layers);

        // ---- sources ----
        String source = cfg.get("track.source", "auto");
        Swimmer swimmer = null;
        boolean toyVcov = toy >= 0 && cfg.getB("toy.vcov.enable", false);
        if (toyVcov || (toy < 0 && (source.equals("swim") || cfg.get("track.prior", "diag").equalsIgnoreCase("cov")))) {   // the plain toy needs no field maps
            swimmer = new Swimmer(geom, layers,
                    cfg.get("swim.torusMap", "Symm_torus_r2501_phi16_z251_24Apr2018.dat"),
                    cfg.get("swim.solenoidMap", "Symm_solenoid_r601_phi1_z1201_13June2018.dat"),
                    cfg.getD("swim.solenoidShift_cm", 0.0));
        }
        EventProvider ev;
        if (toy >= 0) ev = new ToyEventProvider(cfg, geom, layers, toy, swimmer);
        else ev = new HipoEventProvider(files, source, swimmer, geom.nLayers, cfg.getI("events.max", 0),
                cfg.getI("events.skip", 0), cfg.getI("events.maxPerFile", 0));

        // ---- outputs ----
        String milleFile = outPrefix + ".bin";
        int textRecords = cfg.getI("mille.textRecords", 5);
        MilleWriter mille = new MilleWriter(milleFile, textRecords > 0 ? outPrefix + "_mille_dump.txt" : null, textRecords);
        boolean writeCsv = cfg.getB("csv.write", true);
        Aligner aligner = new Aligner(cfg, geom, layers, mille, writeCsv ? outPrefix + "_residuals.csv" : null);
        aligner.setSwimmer(swimmer);
        aligner.writeLabels(outPrefix + "_labels.txt", align);

        System.out.println("[fmt-mille] effective configuration:");
        cfg.dumpUsed(System.out);

        long report = cfg.getI("events.report", 50000);
        if (swimmer != null) {
            // fixed field scales only if configured; otherwise the provider applies each event's RUN::config scales
            swimmer.setOverrides(cfg.has("swim.solenoidScale") ? cfg.getD("swim.solenoidScale", 0) : null,
                                 cfg.has("swim.torusScale") ? cfg.getD("swim.torusScale", 0) : null);
        }
        while (ev.next()) {
            if (swimmer != null && !swimmer.isReady()) {
                // no RUN::config in this event, so the provider could not set the field: use the provider's values
                swimmer.ensureField(ev.solenoid(), ev.torus());
                if (source.equals("swim")) for (Track t : ev.tracks()) swimmer.fillStates(t);
            }
            aligner.processEvent(ev);
            if (report > 0 && ev.eventsRead() % report == 0) {
                System.out.printf(Locale.US, "[fmt-mille] %d events, %d records%n", ev.eventsRead(), aligner.records());
            }
        }
        ev.close();
        mille.close();
        aligner.close();

        String summary = aligner.summary();
        System.out.println("[fmt-mille] summary:\n" + summary);
        try (PrintWriter pw = new PrintWriter(outPrefix + "_summary.txt")) {
            pw.println("input: " + (toy >= 0 ? "toy " + toy : files));
            pw.println("run " + run + " variation " + variation + " source " + (ev instanceof HipoEventProvider ? ((HipoEventProvider) ev).activeSource() : "toy"));
            pw.println(summary);
            pw.println("mille binary: " + milleFile + " records=" + mille.records() + " measurements(incl. priors)=" + mille.measurements());
        }
        System.out.printf(Locale.US, "[fmt-mille] wrote %s (%d records) in %.1f s%n", milleFile, mille.records(), (System.currentTimeMillis() - t0) / 1000.);
    }

    /** Run number from the first RUN::config bank of a file. */
    static int peekRun(String file) {
        HipoReader r = new HipoReader();
        r.open(file);
        if (!r.getSchemaFactory().hasSchema("RUN::config")) return 0;
        Bank b = new Bank(r.getSchemaFactory().getSchema("RUN::config"));
        Event e = new Event();
        int run = 0;
        while (r.hasNext()) {
            r.nextEvent(e);
            e.read(b);
            if (b.getRows() > 0) { run = b.getInt("run", 0); if (run > 0) break; }
        }
        return run;
    }
}
