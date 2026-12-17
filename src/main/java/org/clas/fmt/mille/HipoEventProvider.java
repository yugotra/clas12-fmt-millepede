package org.clas.fmt.mille;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlab.jnp.hipo4.data.Bank;
import org.jlab.jnp.hipo4.data.Event;
import org.jlab.jnp.hipo4.data.SchemaFactory;
import org.jlab.jnp.hipo4.io.HipoReader;

/**
 * Reads FMT clusters and DC reference tracks from HIPO files.
 *
 * Track sources (config track.source):
 *   rec  : REC::Particle + REC::Track (detector 6) + REC::Traj FMT points (detector 8)
 *   tb   : TimeBasedTrkg::TBTracks + TimeBasedTrkg::Trajectory FMT points
 *   swim : TBTracks (or REC::Particle) vertex/momentum swum through the field to each layer plane
 *   auto : tb if the time-based banks are present, else rec
 * A track's state at a layer is the straight line through the trajectory point.
 */
public class HipoEventProvider implements EventProvider {

    public static final int FMT_DETECTOR_ID = 8;
    public static final int DC_DETECTOR_ID  = 6;

    private final List<String> files;
    private int fileIdx = -1;
    private HipoReader reader;
    private Event event = new Event();
    private Bank bRun, bPart, bRTrack, bRTraj, bTB, bTBTraj, bClu, bFTrk, bCov, bRCov;
    private final String source;
    private String activeSource;
    private final Swimmer swimmer;
    private final int nLayers;
    private final long maxEvents, skipEvents, maxPerFile;
    private long nRead = 0, nReadThisFile = 0;
    private int run = 0; private long eventNumber = 0; private double torus = 0, solenoid = 0;
    private List<Track> tracks = new ArrayList<>();
    private List<Cluster>[] clusters;
    private final Set<String> warned = new HashSet<>();

    public HipoEventProvider(List<String> files, String source, Swimmer swimmer, int nLayers, long maxEvents, long skipEvents) {
        this(files, source, swimmer, nLayers, maxEvents, skipEvents, 0);
    }

    /**
     * @param maxPerFile stop reading a file after this many events and move to the next one (0 = no limit).
     *                   Use it to keep two samples, typically the two torus polarities, from contributing
     *                   in proportion to their length: the polarity-odd bias cancels only when both
     *                   contribute equally.
     */
    public HipoEventProvider(List<String> files, String source, Swimmer swimmer, int nLayers, long maxEvents, long skipEvents, long maxPerFile) {
        this.files = files;
        this.source = source;
        this.swimmer = swimmer;
        this.nLayers = nLayers;
        this.maxEvents = maxEvents;
        this.skipEvents = skipEvents;
        this.maxPerFile = maxPerFile;
    }

    public String activeSource() { return activeSource; }

    private void closeReader() {
        if (reader != null) { reader.close(); reader = null; }
    }

    @Override public void close() { closeReader(); }

    private boolean openNext() {
        closeReader();
        fileIdx++;
        nReadThisFile = 0;
        if (fileIdx >= files.size()) return false;
        reader = new HipoReader();
        reader.open(files.get(fileIdx));
        SchemaFactory sf = reader.getSchemaFactory();
        bRun    = bank(sf, "RUN::config");
        bPart   = bank(sf, "REC::Particle");
        bRTrack = bank(sf, "REC::Track");
        bRTraj  = bank(sf, "REC::Traj");
        bTB     = bank(sf, "TimeBasedTrkg::TBTracks");
        bTBTraj = bank(sf, "TimeBasedTrkg::Trajectory");
        bClu    = bank(sf, "FMT::Clusters");
        bFTrk   = bank(sf, "FMT::Tracks");
        bCov    = bank(sf, "TimeBasedTrkg::TBCovMat");
        bRCov   = bank(sf, "REC::CovMat");
        if (bClu == null) throw new RuntimeException("FMT::Clusters schema missing in " + files.get(fileIdx));
        String s = source;
        if (s.equals("auto")) s = (bTB != null && bTBTraj != null) ? "tb" : "rec";
        if (s.equals("tb") && (bTB == null || bTBTraj == null)) throw new RuntimeException("track.source=tb but TimeBasedTrkg banks missing");
        if (s.equals("rec") && (bPart == null || bRTrack == null || bRTraj == null)) throw new RuntimeException("track.source=rec but REC banks missing");
        if (s.equals("swim") && bTB == null && bPart == null) throw new RuntimeException("track.source=swim but no track bank");
        if (activeSource == null || !activeSource.equals(s)) {
            System.out.println("[fmt-mille] file " + files.get(fileIdx) + " : track source = " + s);
        }
        activeSource = s;
        return true;
    }

    private static Bank bank(SchemaFactory sf, String name) {
        return sf.hasSchema(name) ? new Bank(sf.getSchema(name)) : null;
    }

    @Override
    public boolean next() throws Exception {
        if (maxEvents > 0 && nRead >= maxEvents + skipEvents) return false;
        while (true) {
            if (reader == null && !openNext()) return false;
            if (!reader.hasNext() || (maxPerFile > 0 && nReadThisFile >= maxPerFile)) { closeReader(); continue; }
            reader.nextEvent(event);
            nRead++; nReadThisFile++;
            if (nRead <= skipEvents) continue;
            break;
        }
        readEvent();
        return true;
    }

    @SuppressWarnings("unchecked")
    private void readEvent() {
        if (bRun != null) {
            event.read(bRun);
            if (bRun.getRows() > 0) {
                run = bRun.getInt("run", 0);
                eventNumber = bRun.getInt("event", 0);
                torus = bRun.getFloat("torus", 0);
                solenoid = bRun.getFloat("solenoid", 0);
                // the field of this event, before any swim: a job may mix files of both torus polarities
                if (swimmer != null) swimmer.ensureField(solenoid, torus);
            }
        }
        // clusters
        clusters = new List[nLayers];
        for (int i = 0; i < nLayers; i++) clusters[i] = new ArrayList<>();
        event.read(bClu);
        for (int i = 0; i < bClu.getRows(); i++) {
            Cluster c = new Cluster();
            c.index = bClu.getInt("index", i);
            c.layer = bClu.getInt("layer", i);
            if (c.layer < 1 || c.layer > nLayers) continue;
            c.size = bClu.getInt("size", i);
            c.centroid = bClu.getFloat("centroid", i);
            c.centroidError = bClu.getFloat("centroidError", i);
            c.energy = bClu.getFloat("energy", i);
            c.time = bClu.getFloat("time", i);
            c.seedStrip = bClu.getInt("seedStrip", i);
            c.trackIndex = bClu.getInt("trackIndex", i);
            clusters[c.layer - 1].add(c);
        }
        // FMT refit flags (index = row of the DC track)
        Set<Integer> refit = new HashSet<>();
        if (bFTrk != null) {
            event.read(bFTrk);
            for (int i = 0; i < bFTrk.getRows(); i++) {
                if (bFTrk.getInt("status", i) == 0) refit.add(bFTrk.getInt("index", i));
            }
        }
        tracks = new ArrayList<>();
        switch (activeSource) {
            case "tb":   readTB(refit, false); break;
            case "swim": if (bTB != null) readTB(refit, true); else readREC(refit, true); break;
            default:     readREC(refit, false); break;
        }
    }

    private void readTB(Set<Integer> refit, boolean swim) {
        event.read(bTB);
        Map<Integer, Track> byId = new HashMap<>();
        for (int i = 0; i < bTB.getRows(); i++) {
            Track t = new Track();
            t.index = i;
            t.id = bTB.getInt("id", i);
            t.sector = bTB.getInt("sector", i);
            t.q = bTB.getInt("q", i);
            t.chi2 = bTB.getFloat("chi2", i);
            t.ndf = bTB.getInt("ndf", i);
            t.status = bTB.getInt("status", i);
            t.vx = bTB.getFloat("Vtx0_x", i); t.vy = bTB.getFloat("Vtx0_y", i); t.vz = bTB.getFloat("Vtx0_z", i);
            t.px = bTB.getFloat("p0_x", i); t.py = bTB.getFloat("p0_y", i); t.pz = bTB.getFloat("p0_z", i);
            t.p = Math.sqrt(t.px * t.px + t.py * t.py + t.pz * t.pz);
            t.fmtRefit = refit.contains(i);
            byId.put(t.id, t);
            tracks.add(t);
        }
        if (bCov != null) {
            event.read(bCov);
            for (int i = 0; i < bCov.getRows(); i++) {
                Track t = byId.get((int) bCov.getShort("id", i));
                if (t == null) continue;
                double[][] c = new double[6][6];
                for (int r = 0; r < 6; r++) for (int k = 0; k < 6; k++) c[r][k] = bCov.getFloat("C" + (r + 1) + (k + 1), i);
                t.cov6 = c;
            }
        }
        if (swim) {
            if (swimmer.isReady()) for (Track t : tracks) swimmer.fillStates(t);
        } else {
            event.read(bTBTraj);
            for (int i = 0; i < bTBTraj.getRows(); i++) {
                if (bTBTraj.getInt("detector", i) != FMT_DETECTOR_ID) continue;
                Track t = byId.get(bTBTraj.getInt("id", i));
                if (t == null) continue;
                int layer = bTBTraj.getInt("layer", i);
                if (layer < 1 || layer > nLayers) continue;
                t.states.put(layer, new Track.State(bTBTraj.getFloat("x", i), bTBTraj.getFloat("y", i), bTBTraj.getFloat("z", i),
                        bTBTraj.getFloat("tx", i), bTBTraj.getFloat("ty", i), bTBTraj.getFloat("tz", i)));
            }
        }
    }

    private void readREC(Set<Integer> refit, boolean swim) {
        event.read(bPart);
        event.read(bRTrack);
        Map<Integer, Track> byPindex = new HashMap<>();
        for (int i = 0; i < bRTrack.getRows(); i++) {
            if (bRTrack.getInt("detector", i) != DC_DETECTOR_ID) continue;
            int pindex = bRTrack.getInt("pindex", i);
            if (pindex < 0 || pindex >= bPart.getRows()) continue;
            Track t = new Track();
            t.index = bRTrack.getInt("index", i);
            t.id = pindex;
            t.sector = bRTrack.getInt("sector", i);
            t.q = bRTrack.getInt("q", i);
            t.chi2 = bRTrack.getFloat("chi2", i);
            t.ndf = bRTrack.getInt("NDF", i);
            t.status = bRTrack.getInt("status", i);
            t.pid = bPart.getInt("pid", pindex);
            t.px = bPart.getFloat("px", pindex); t.py = bPart.getFloat("py", pindex); t.pz = bPart.getFloat("pz", pindex);
            t.vx = bPart.getFloat("vx", pindex); t.vy = bPart.getFloat("vy", pindex); t.vz = bPart.getFloat("vz", pindex);
            t.p = Math.sqrt(t.px * t.px + t.py * t.py + t.pz * t.pz);
            if (t.q == 0) t.q = bPart.getInt("charge", pindex);
            t.fmtRefit = refit.contains(t.index);
            byPindex.put(pindex, t);
            tracks.add(t);
        }
        if (bRCov != null) {
            // REC::CovMat: upper triangle of the same lab-frame vertex covariance as TBCovMat, keyed by pindex
            event.read(bRCov);
            for (int i = 0; i < bRCov.getRows(); i++) {
                Track t = byPindex.get((int) bRCov.getShort("pindex", i));
                if (t == null) continue;
                double[][] c = new double[6][6];
                for (int r = 0; r < 6; r++) for (int k = r; k < 6; k++) c[r][k] = c[k][r] = bRCov.getFloat("C" + (r + 1) + (k + 1), i);
                t.cov6 = c;
            }
        }
        if (swim) {
            if (swimmer.isReady()) for (Track t : tracks) swimmer.fillStates(t);
        } else {
            event.read(bRTraj);
            for (int i = 0; i < bRTraj.getRows(); i++) {
                if (bRTraj.getInt("detector", i) != FMT_DETECTOR_ID) continue;
                Track t = byPindex.get(bRTraj.getInt("pindex", i));
                if (t == null) continue;
                int layer = bRTraj.getInt("layer", i);
                if (layer < 1 || layer > nLayers) continue;
                t.states.put(layer, new Track.State(bRTraj.getFloat("x", i), bRTraj.getFloat("y", i), bRTraj.getFloat("z", i),
                        bRTraj.getFloat("cx", i), bRTraj.getFloat("cy", i), bRTraj.getFloat("cz", i)));
            }
        }
    }

    @Override public int run() { return run; }
    @Override public long eventNumber() { return eventNumber; }
    @Override public double torus() { return torus; }
    @Override public double solenoid() { return solenoid; }
    @Override public List<Track> tracks() { return tracks; }
    @Override public List<Cluster>[] clusters() { return clusters; }
    @Override public long eventsRead() { return nRead; }
}
