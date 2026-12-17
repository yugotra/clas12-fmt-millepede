// Standalone FMT track re-fit for alignment validation.
// Re-runs the coatjava FMT reconstruction (clustering, DC-track matching, Kalman refit, swim to the
// beam line) on skimmed files that contain FMT::Hits + REC::Particle/REC::Track, with the FMT
// alignment constants taken either from CCDB or from a text file, and writes one CSV row per DC track
// with the DC and FMT vertices for the vertex-resolution comparison (vertex_compare.py).
//
//   run-groovy fmt_refit_vertex.groovy -var rge_spring2024 [-align file.txt] -conditions manifest.json [-skip S] [-n N] [-o out.csv] files...
//   -skip S ignores the first S events read (counted over all input files; use one file per run) (to evaluate on events a fit did not use); -n N then counts all events
//   of a file including the skipped ones, so the first S+K events with -skip S -n S+K gives K evaluated events.
import groovy.json.JsonSlurper
import org.jlab.jnp.hipo4.io.HipoReader
import org.jlab.jnp.hipo4.data.*
import org.jlab.detector.calib.utils.DatabaseConstantProvider
import org.jlab.geom.base.ConstantProvider
import org.jlab.geom.detector.fmt.FMTFactory
import org.jlab.geom.prim.Point3D
import org.jlab.geom.prim.Vector3D
import org.jlab.rec.fmt.Constants
import org.jlab.rec.fmt.hit.Hit
import org.jlab.rec.fmt.cluster.Cluster
import org.jlab.rec.fmt.track.Track
import org.jlab.rec.fmt.track.Trajectory
import org.jlab.rec.fmt.track.fit.KFitter
import org.jlab.clas.swimtools.Swim
import org.jlab.clas.swimtools.Swimmer
import cnuphys.magfield.MagneticFields
import org.jlab.utils.CLASResources

// ---------- options ----------
String variation = "rge_spring2024"; String alignFile = null; int nmax = -1; String out = "refit.csv"
String conditionsFile = null; boolean legacyFields = false; int skipN = 0
List<String> files = []
for (int i = 0; i < args.length; i++) {
    switch (args[i]) {
        case "-conditions": conditionsFile = args[++i]; break
        case "-legacy-fields": legacyFields = true; break
        case "-var":   variation = args[++i]; break
        case "-align": alignFile = args[++i]; break
        case "-n":     nmax = args[++i].toInteger(); break
        case "-skip":  skipN = args[++i].toInteger(); break
        case "-o":     out = args[++i]; break
        default:       files << args[i]
    }
}
if (files.isEmpty()) { System.err.println("usage: run-groovy fmt_refit_vertex.groovy -var VAR [-align file] (-conditions manifest.json | -legacy-fields) [-n N] [-o out.csv] files"); System.exit(2) }

// Explicit provenance is required: reduced skims may omit COAT::config. Never silently
// substitute the current shell's field maps or assume that another file has the same conditions.
if (legacyFields == (conditionsFile != null)) throw new IllegalArgumentException('choose -conditions manifest.json OR -legacy-fields (historical reproduction only)')
def conditions = conditionsFile ? new JsonSlurper().parse(new File(conditionsFile)) : null
if (conditions != null) {
    if (!conditions.ccdbConnection || System.getenv('CCDB_CONNECTION') != conditions.ccdbConnection)
        throw new IllegalArgumentException('CCDB_CONNECTION must match the conditions manifest')
    files.each { fn ->
        def c = conditions.files[new File(fn).canonicalPath]
        if (c == null) throw new IllegalArgumentException("no conditions for $fn")
        ['variation','timestamp','torusMap','solenoidMap','solenoidShiftCm','torusShiftCm','provenance'].each { key ->
            if (!c.containsKey(key) || c[key] == null) throw new IllegalArgumentException("missing $key for $fn")
        }
        if (c.variation != variation) throw new IllegalArgumentException("variation mismatch for $fn")
        if (!(c.torusShiftCm instanceof List) || c.torusShiftCm.size()!=3) throw new IllegalArgumentException('torusShiftCm must have three values')
        if (!c.provenance.toString().trim()) throw new IllegalArgumentException('empty provenance')
    }
}
println legacyFields ? 'WARNING: explicitly requested historical symmetric-map / zero-shift fields' : "conditions manifest: $conditionsFile"
def activeConditions = null
String activeFieldKey = null

/** ConstantProvider that overrides /geometry/fmt/alignment with values from a CCDB-format text file. */
class OverrideProvider implements ConstantProvider {
    ConstantProvider base; Map<String, List<Double>> over = [:]
    OverrideProvider(ConstantProvider base, String fn) {
        this.base = base
        String[] names = ["deltaX", "deltaY", "deltaZ", "rotX", "rotY", "rotZ"]
        names.each { over["/geometry/fmt/alignment/" + it] = [0d, 0d, 0d, 0d, 0d, 0d] }
        new File(fn).eachLine { line ->
            String s = line.trim(); if (!s || s.startsWith("#")) return
            String[] t = s.split("\\s+"); if (t.length < 9) return
            int L = t[1].toInteger(); if (L < 1 || L > 6) return
            for (int k = 0; k < 6; k++) over["/geometry/fmt/alignment/" + names[k]][L - 1] = t[3 + k].toDouble()
        }
    }
    boolean hasConstant(String n) { over.containsKey(n) || base.hasConstant(n) }
    int length(String n) { over.containsKey(n) ? over[n].size() : base.length(n) }
    double getDouble(String n, int i) { over.containsKey(n) ? over[n][i] : base.getDouble(n, i) }
    int getInteger(String n, int i) { over.containsKey(n) ? (int) Math.round(over[n][i]) : base.getInteger(n, i) }
}

// ---------- per-run initialisation ----------
int run = -1; double xB = 0, yB = 0; Swim swim = null
def initRun = { int r, double torus, double solenoid ->
    DatabaseConstantProvider cp = activeConditions != null && activeConditions.timestamp != 'latest'
        ? new DatabaseConstantProvider(r, variation, activeConditions.timestamp.toString())
        : new DatabaseConstantProvider(r, variation)
    ["/geometry/fmt/fmt_global", "/geometry/fmt/fmt_layer_noshim", "/geometry/fmt/alignment", "/geometry/beam/position"].each { cp.loadTable(it) }
    ConstantProvider prov = alignFile ? new OverrideProvider(cp, alignFile) : cp
    Constants.setDetector(new FMTFactory().createDetectorCLAS(prov))
    xB = cp.getDouble("/geometry/beam/position/x_offset", 0); yB = cp.getDouble("/geometry/beam/position/y_offset", 0)
    println "run $r variation $variation alignment ${alignFile ?: 'CCDB'} beam offset ($xB,$yB) cm"
    (1..3).each { L -> def p = Constants.getLayer(L).getPlane(); println "  L$L plane z=${String.format('%.4f', p.point().z())} cm" }
    String torusMap = legacyFields ? 'Symm_torus_r2501_phi16_z251_24Apr2018.dat' : activeConditions.torusMap
    String solenoidMap = legacyFields ? 'Symm_solenoid_r601_phi1_z1201_13June2018.dat' : activeConditions.solenoidMap
    String fieldKey = torusMap + ':' + solenoidMap
    if (fieldKey != activeFieldKey) {
        String mapDir = CLASResources.getResourcePath("etc") + "/data/magfield"
        MagneticFields.getInstance().initializeMagneticFields(mapDir, torusMap, solenoidMap)
        activeFieldKey = fieldKey
    }
    def ts = legacyFields ? [0d,0d,0d] : activeConditions.torusShiftCm
    double sz = legacyFields ? 0d : activeConditions.solenoidShiftCm as double
    Swimmer.setMagneticFieldsScales(solenoid, torus, 0d, 0d, sz, ts[0] as double, ts[1] as double, ts[2] as double)
    // The installed Swimmer setter is initialization-only. Never silently
    // process a later run with stale scales in the same JVM.
    assert MagneticFields.getInstance().getTorus().getScaleFactor() == torus : 'Torus scale not applied; use a separate JVM per field configuration'
    assert MagneticFields.getInstance().getSolenoid().getScaleFactor() == solenoid : 'Solenoid scale not applied; use a separate JVM per field configuration'
    swim = new Swim()
    println "  maps $torusMap / $solenoidMap, scales $torus / $solenoid, solenoid z=$sz cm, torus shifts=$ts"
    cp.disconnect()
}

/** DC trajectory at an FMT layer plane (same as org.jlab.rec.fmt.track.Track.getTrajectory). */
def dcTraj = { Track t, int layer ->
    Vector3D p = Constants.getLayer(layer).getPlane().point().toVector3D()
    Vector3D n = Constants.getLayer(layer).getPlane().normal()
    Vector3D v = new Vector3D(t.getX(), t.getY(), t.getZ())
    double d = p.dot(n)
    if (v.dot(n) >= d) return null
    swim.SetSwimParameters(t.getX(), t.getY(), t.getZ(), t.getPx(), t.getPy(), t.getPz(), t.getQ())
    double[] r = swim.SwimToPlaneBoundary(d, n, 1)
    if (r == null) return null
    double pm = t.getP()
    return new Trajectory(layer, r[0], r[1], r[2], r[3] / pm, r[4] / pm, r[5] / pm, r[6])
}

PrintWriter csv = new PrintWriter(out)
csv.println("event,run,index,pid,status,chi2pid,sector,q,p,theta,phi,vx,vy,vz_dc,vz_fmt,nclu,chi2_fmt,vz_fmtbank,status_fmtbank,daq_event")
long nEv = 0, nTrk = 0, nRefit = 0
files.each { fn ->
    activeConditions = conditions != null ? conditions.files[new File(fn).canonicalPath] : null
    run = -1
    double previousTorus = Double.NaN, previousSolenoid = Double.NaN
    HipoReader r = new HipoReader(); r.open(fn); def sf = r.getSchemaFactory()
    def bRun = new Bank(sf.getSchema("RUN::config")), bHit = new Bank(sf.getSchema("FMT::Hits")), bPart = new Bank(sf.getSchema("REC::Particle")),
        bTrk = new Bank(sf.getSchema("REC::Track")), bFT = sf.hasSchema("FMT::Tracks") ? new Bank(sf.getSchema("FMT::Tracks")) : null
    Event ev = new Event()
    while (r.hasNext() && (nmax < 0 || nEv < nmax)) {
        r.nextEvent(ev); nEv++
        if (nEv <= skipN) continue
        ev.read(bRun); ev.read(bHit); ev.read(bPart); ev.read(bTrk); if (bFT != null) ev.read(bFT)
        if (bRun.getRows() == 0) continue
        int rr = bRun.getInt("run", 0)
        double torus = bRun.getFloat("torus", 0), solenoid = bRun.getFloat("solenoid", 0)
        if (activeConditions != null && activeConditions.containsKey('run') && rr != (activeConditions.run as int)) throw new IllegalArgumentException('run does not match manifest')
        if (rr != run || torus != previousTorus || solenoid != previousSolenoid) {
            run = rr; initRun(run, torus, solenoid); previousTorus = torus; previousSolenoid = solenoid
        }
        // hits -> clusters
        List<Hit> hits = new ArrayList<>()
        for (int i = 0; i < bHit.getRows(); i++) {
            Hit h = new Hit(i, bHit.getInt("layer", i), bHit.getInt("strip", i), bHit.getFloat("energy", i), bHit.getFloat("time", i))
            h.setStatus(bHit.getInt("status", i)); hits.add(h)
        }
        Collections.sort(hits)
        List<Cluster> clusters = hits.isEmpty() ? [] : Cluster.findClusters(hits)
        // DC tracks from the REC banks (DC-only kinematics)
        List<Track> tracks = []; Map<Track, Integer> pidx = [:]
        def fmtBank = [:]; if (bFT != null) for (int i = 0; i < bFT.getRows(); i++) fmtBank[bFT.getInt("index", i)] = i
        for (int i = 0; i < bTrk.getRows(); i++) {
            if (bTrk.getInt("detector", i) != 6) continue
            int pi = bTrk.getInt("pindex", i); if (pi < 0 || pi >= bPart.getRows()) continue
            Track t = new Track(); t.setIndex(bTrk.getInt("index", i)); t.setSector(bTrk.getInt("sector", i)); t.setQ(bPart.getInt("charge", pi)); t.setStatus(1)
            t.setX(bPart.getFloat("vx", pi)); t.setY(bPart.getFloat("vy", pi)); t.setZ(bPart.getFloat("vz", pi))
            t.setPx(bPart.getFloat("px", pi)); t.setPy(bPart.getFloat("py", pi)); t.setPz(bPart.getFloat("pz", pi))
            if (t.getP() <= 0) continue
            for (int L = 1; L <= Constants.NLAYERS; L++) { def trj = dcTraj(t, L); if (trj != null) t.setDCTraj(trj) }
            tracks << t; pidx[t] = pi
        }
        // ---- FMTEngine logic: seeds, duplicate removal, Kalman refit ----
        for (Track t : tracks) {
            for (Cluster c : clusters) { def trj = t.getDCTraj(c.getLayer()); if (trj == null) continue
                if (c.distance(trj.getPosition()) < Constants.CIRCLECONFUSION) t.addCluster(c) }
            t.filterClusters(0)
        }
        for (Track t : tracks) for (int L = 1; L <= Constants.NLAYERS; L++) {
            Cluster c = t.getCluster(L); if (c == null) continue
            double doca = c.distance(t.getDCTraj(L).getPosition())
            if (c.getTrackIndex() < 0) { c.setTrackIndex(tracks.indexOf(t)); c.setDoca(doca) }
            else { Track other = tracks[c.getTrackIndex()]
                if (t.getSeedQuality() > other.getSeedQuality()) { other.clearClusters(L); c.setTrackIndex(tracks.indexOf(t)); c.setDoca(doca) } }
        }
        for (Track t : tracks) {
            nTrk++
            int pi = pidx[t]
            double vzF = Double.NaN, chi2F = Double.NaN; int nclu = t.getClusters().size()
            if (nclu >= 2) {
                KFitter kf = new KFitter(t, swim, 0); kf.runFitter(t.getSector())
                kf.totNumIter = 1; kf.filterOn = false; kf.runFitter(t.getSector())
                if (kf.finalStateVec != null) {
                    def sv = kf.finalStateVec; int charge = (int) Math.signum(sv.Q)
                    swim.SetSwimParameters(sv.x, sv.y, sv.z, -sv.getPx(), -sv.getPy(), -sv.getPz(), -charge)
                    double[] Vt = swim.SwimToBeamLine(xB, yB)
                    if (Vt != null && Vt[6] >= Constants.MIN_SWIM_PATH) { vzF = Vt[2]; chi2F = kf.chi2; nRefit++ }
                }
            }
            def fb = fmtBank[t.getIndex()]
            double vzB = fb != null ? bFT.getFloat("Vtx0_z", fb) : Double.NaN; int stB = fb != null ? bFT.getInt("status", fb) : -1
            double p = t.getP(), th = Math.toDegrees(Math.acos(t.getPz() / p)), ph = Math.toDegrees(Math.atan2(t.getPy(), t.getPx()))
            csv.println(String.format(Locale.US, "%d,%d,%d,%d,%d,%.2f,%d,%d,%.3f,%.2f,%.2f,%.3f,%.3f,%.4f,%.4f,%d,%.3f,%.4f,%d,%d",
                nEv, run, t.getIndex(), bPart.getInt("pid", pi), bPart.getInt("status", pi), bPart.getFloat("chi2pid", pi), t.getSector(), t.getQ(),
                p, th, ph, t.getX(), t.getY(), t.getZ(), vzF, nclu, chi2F, vzB, stB, bRun.getInt("event", 0)))
        }
        if (nEv % 20000 == 0) println "  $nEv events, $nTrk DC tracks, $nRefit FMT refits"
    }
    r.close()
}
csv.close()
println "done: events=$nEv tracks=$nTrk refits=$nRefit -> $out"
