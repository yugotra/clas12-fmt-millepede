// Skim for the FMT alignment: keep only the events that can produce a measurement, and only the banks
// the alignment and its validation need. Typical reduction is a factor 5 to 20 in events and far more
// in size, which is what makes many-file samples practical.
//
//   run-groovy skim_fmt_alignment.groovy -o out.hipo [options] in1.hipo [in2.hipo ...]
//
//   -layers 1,2,3      FMT layers to consider (default 1,2,3)
//   -minlayers 2       how many layers must be usable in the event (default 2)
//   -rmin 4.0          inner radius of the usable region, cm (default 4.0)
//   -rmax 18.8         outer radius, cm (default 18.8)
//   -dz 3.0            how far in z the aligned plane may sit from the reconstructed one, cm (default 3)
//   -n 0               stop after this many input events, 0 = all
//   -banks "A,B,..."   override the output bank list
//   -report 200000     progress interval
//
// An event is kept when, for at least `minlayers` of the requested layers, a DC track has a trajectory
// point at that layer inside the radial band AND the layer has at least one cluster. Both conditions are
// necessary for the alignment to form a residual, so nothing usable is lost.
//
// Deliberately geometry-free: the radius is taken in the lab frame from the trajectory point, not in the
// disk's local frame, so the skim never depends on the alignment constants it is meant to help measure.
// Two effects are absorbed by widening the band rather than by modelling them. The disk centre is offset
// from the beam axis by a few mm, and the aligned plane can sit a few cm from the plane the
// reconstruction used, so the track moves radially by tan(theta) * dz before it gets there. The second is
// the larger: at 30 degrees and 3 cm it is 1.7 cm. The band is therefore opened per track by
// tan(theta) * dz, with dz configurable. No cut is applied on momentum, track quality or the
// cluster-to-track distance, for the same reason: those belong in the fit, where they can be changed
// without re-skimming.
import org.jlab.jnp.hipo4.io.HipoReader
import org.jlab.jnp.hipo4.io.HipoWriter
import org.jlab.jnp.hipo4.data.Event
import org.jlab.jnp.hipo4.data.Bank
import org.jlab.jnp.hipo4.data.SchemaFactory

String out = "fmtskim.hipo"
List<Integer> layers = [1, 2, 3]
int minLayers = 2, report = 200000
double rMin = 4.0, rMax = 18.8, maxDz = 3.0
long nMax = 0
List<String> inputs = []
List<String> outBanks = ["RUN::config", "REC::Particle", "REC::Track", "REC::Traj", "REC::Calorimeter",
                         "FMT::Hits", "FMT::Clusters", "FMT::Tracks", "FMT::Trajectory",
                         "TimeBasedTrkg::TBTracks", "TimeBasedTrkg::Trajectory"]
for (int i = 0; i < args.length; i++) {
    switch (args[i]) {
        case "-o":         out = args[++i]; break
        case "-layers":    layers = args[++i].split(',').collect { it.trim().toInteger() }; break
        case "-minlayers": minLayers = args[++i].toInteger(); break
        case "-rmin":      rMin = args[++i].toDouble(); break
        case "-rmax":      rMax = args[++i].toDouble(); break
        case "-dz":        maxDz = args[++i].toDouble(); break
        case "-n":         nMax = args[++i].toLong(); break
        case "-banks":     outBanks = args[++i].split(',').collect { it.trim() }; break
        case "-report":    report = args[++i].toInteger(); break
        default:           inputs << args[i]
    }
}
if (inputs.isEmpty()) { System.err.println("usage: run-groovy skim_fmt_alignment.groovy -o out.hipo in.hipo [...]"); System.exit(2) }
final int FMT_DET = 8

// schemas from the first input
HipoReader r0 = new HipoReader(); r0.open(inputs[0]); SchemaFactory sf = r0.getSchemaFactory()
for (String n : ["FMT::Clusters"]) if (!sf.hasSchema(n)) { System.err.println("ERROR: $n missing in ${inputs[0]}"); System.exit(3) }
boolean hasRecTraj = sf.hasSchema("REC::Traj"), hasTbTraj = sf.hasSchema("TimeBasedTrkg::Trajectory")
if (!hasRecTraj && !hasTbTraj) { System.err.println("ERROR: neither REC::Traj nor TimeBasedTrkg::Trajectory in ${inputs[0]}"); System.exit(3) }
println "trajectory source: " + (hasRecTraj ? "REC::Traj" : "TimeBasedTrkg::Trajectory") + (hasRecTraj && hasTbTraj ? " (both present)" : "")

Bank bClu = new Bank(sf.getSchema("FMT::Clusters"))
Bank bAdc = sf.hasSchema("FMT::adc") ? new Bank(sf.getSchema("FMT::adc")) : null
Bank bRecTraj = hasRecTraj ? new Bank(sf.getSchema("REC::Traj")) : null
Bank bTbTraj = hasTbTraj ? new Bank(sf.getSchema("TimeBasedTrkg::Trajectory")) : null
Map<String, Bank> keep = new LinkedHashMap<>()
outBanks.each { if (sf.hasSchema(it)) keep[it] = new Bank(sf.getSchema(it)) else println "note: no schema $it, skipping" }

HipoWriter w = new HipoWriter()
sf.getSchemaList().each { w.getSchemaFactory().addSchema(it) }
w.setCompressionType(2)
w.open(out)

long nRead = 0, nKept = 0, nNoClu = 0, nNoTraj = 0, nNoAcc = 0, nFewLayers = 0, nAdc = 0
long[] layerUsable = new long[7]
long t0 = System.currentTimeMillis()

inputs.each { inFile ->
    HipoReader r = new HipoReader(); r.open(inFile)
    Event ev = new Event()
    while (r.hasNext() && (nMax <= 0 || nRead < nMax)) {
        r.nextEvent(ev); nRead++
        if (bAdc != null) { ev.read(bAdc); nAdc += bAdc.getRows() }
        ev.read(bClu)
        if (bClu.getRows() == 0) { nNoClu++; continue }
        Set<Integer> withClusters = new HashSet<>()
        for (int i = 0; i < bClu.getRows(); i++) withClusters.add(bClu.getInt("layer", i))
        if (layers.every { !withClusters.contains(it) }) { nNoClu++; continue }

        Set<Integer> usable = new HashSet<>()
        boolean anyTraj = false
        if (bRecTraj != null) {
            ev.read(bRecTraj)
            for (int i = 0; i < bRecTraj.getRows(); i++) {
                if (bRecTraj.getInt("detector", i) != FMT_DET) continue
                anyTraj = true
                int L = bRecTraj.getInt("layer", i)
                if (!layers.contains(L) || !withClusters.contains(L)) continue
                double x = bRecTraj.getFloat("x", i), y = bRecTraj.getFloat("y", i)
                double cx = bRecTraj.getFloat("cx", i), cy = bRecTraj.getFloat("cy", i), cz = bRecTraj.getFloat("cz", i)
                double rr = Math.sqrt(x * x + y * y)
                double slack = Math.abs(cz) > 1e-6 ? Math.sqrt(cx * cx + cy * cy) / Math.abs(cz) * maxDz : maxDz
                if (rr > rMin - slack && rr < rMax + slack) usable.add(L)
            }
        }
        if (usable.size() < minLayers && bTbTraj != null) {
            ev.read(bTbTraj)
            for (int i = 0; i < bTbTraj.getRows(); i++) {
                if (bTbTraj.getInt("detector", i) != FMT_DET) continue
                anyTraj = true
                int L = bTbTraj.getInt("layer", i)
                if (!layers.contains(L) || !withClusters.contains(L)) continue
                double x = bTbTraj.getFloat("x", i), y = bTbTraj.getFloat("y", i)
                double tx = bTbTraj.getFloat("tx", i), ty = bTbTraj.getFloat("ty", i), tz = bTbTraj.getFloat("tz", i)
                double rr = Math.sqrt(x * x + y * y)
                double slack = Math.abs(tz) > 1e-6 ? Math.sqrt(tx * tx + ty * ty) / Math.abs(tz) * maxDz : maxDz
                if (rr > rMin - slack && rr < rMax + slack) usable.add(L)
            }
        }
        if (!anyTraj) { nNoTraj++; continue }
        if (usable.isEmpty()) { nNoAcc++; continue }
        if (usable.size() < minLayers) { nFewLayers++; continue }
        usable.each { layerUsable[it]++ }

        Event outEv = new Event()
        keep.each { name, bank -> ev.read(bank); if (bank.getRows() > 0) outEv.write(bank) }
        w.addEvent(outEv); nKept++
        if (report > 0 && nRead % report == 0) println "  $nRead read, $nKept kept"
    }
    r.close()
}
w.close()
double dt = (System.currentTimeMillis() - t0) / 1000.0
println ""
println "input  : ${inputs.size()} file(s), $nRead events"
double frac = 100.0d * nKept / Math.max((double) nRead, 1.0d)
double redu = nRead / Math.max((double) nKept, 1.0d)
println "kept   : $nKept events (${String.format('%.2f', frac)} %, reduction ${String.format('%.1f', redu)}x) -> $out"
println "dropped: no FMT cluster in the requested layers $nNoClu, no FMT trajectory point $nNoTraj,"
println "         no track inside the radial band $nNoAcc, fewer than $minLayers usable layers $nFewLayers"
println "usable layers in the kept events: " + layers.collect { "L$it=${layerUsable[it]}" }.join('  ')
// When almost nothing survives, say whether the detector had any data at all. The raw bank settles it:
// no clusters can mean the FMT was off, which nothing offline can repair, or that the reconstruction of
// a live detector failed, which is a different problem entirely.
if (nRead > 0 && nKept < 0.01 * nRead) {
    if (bAdc != null && nAdc < 0.05 * nRead)
        println "DIAGNOSIS: the FMT was not reading out in this input: only $nAdc raw channels in $nRead events." +
                " The file is unusable for the alignment; drop the run rather than adjusting the skim."
    else if (bAdc != null)
        println "DIAGNOSIS: the FMT has raw data ($nAdc channels in $nRead events) but almost no usable events." +
                " Look at hit status and timing cuts, or the clustering, rather than at this skim."
    else
        println "DIAGNOSIS: almost nothing survived and there is no FMT::adc bank to say whether the detector" +
                " was live. Run scripts/check_fmt_content.groovy on the unskimmed file."
}
println "time   : ${String.format('%.1f', dt)} s (${String.format('%.0f', nRead / Math.max(dt, 0.001d))} events/s)"
