// Pre-flight: is this file usable for the FMT alignment? One line per file, about a second each.
//
//   run-groovy check_fmt_content.groovy [-n 20000] [-layers 1,2,3] file1.hipo [file2.hipo ...]
//
// Reports, per file, the run conditions and the FMT content at four stages: raw channels, hits,
// clusters, and the trajectory points the reconstruction swims to the disks. The four together separate
// the failure modes that all look alike downstream:
//   no raw channels           the detector was not reading out; nothing can fix it offline
//   raw but no hits, no traj  there are no DC tracks, so FMTEngine returns at its tracks.isEmpty()
//                             check before writing any FMT bank: look at the DC, not at the FMT
//   raw but no hits, traj ok  status or timing cuts removed everything, a calibration problem
//   hits but no clusters      clustering or its configuration
//   clusters but no traj      no DC tracks reach the disks, wrong run type or no field-on tracking
// Trajectory points are present whether or not the FMT has data, since the reconstruction swims to the
// disk planes regardless, so they must never be read as evidence that the detector was on.
import org.jlab.jnp.hipo4.io.HipoReader
import org.jlab.jnp.hipo4.data.*

int nmax = 20000
List<Integer> layers = [1, 2, 3]
List<String> files = []
for (int i = 0; i < args.length; i++) {
    switch (args[i]) {
        case "-n":      nmax = args[++i].toInteger(); break
        case "-layers": layers = args[++i].split(',').collect { it.trim().toInteger() }; break
        default:        files << args[i]
    }
}
if (files.isEmpty()) { System.err.println("usage: run-groovy check_fmt_content.groovy [-n N] file.hipo [...]"); System.exit(2) }

println String.format("%-34s %7s %6s %6s %8s %8s %8s   %-29s %8s  %s",
        "file", "run", "torus", "solen", "events", "raw/ev", "hits/ev", "clusters per event (L1..L6)", "traj/ev", "verdict")
files.each { fn ->
    def r = new HipoReader(); r.open(fn); def sf = r.getSchemaFactory()
    def bank = { String n -> sf.hasSchema(n) ? new Bank(sf.getSchema(n)) : null }
    def bRun = bank("RUN::config"), bAdc = bank("FMT::adc"), bHit = bank("FMT::Hits")
    def bClu = bank("FMT::Clusters"), bTraj = bank("REC::Traj"), bTbTraj = bank("TimeBasedTrkg::Trajectory")
    def ev = new Event(); int n = 0, run = 0
    double torus = 0, solen = 0
    long adc = 0, hits = 0
    double[] clu = new double[7], traj = new double[7]
    while (r.hasNext() && n < nmax) {
        r.nextEvent(ev); n++
        if (bRun) { ev.read(bRun); if (bRun.getRows() > 0) { run = bRun.getInt("run", 0); torus = bRun.getFloat("torus", 0); solen = bRun.getFloat("solenoid", 0) } }
        if (bAdc) { ev.read(bAdc); adc += bAdc.getRows() }
        if (bHit) { ev.read(bHit); hits += bHit.getRows() }
        if (bClu) { ev.read(bClu); for (int i = 0; i < bClu.getRows(); i++) { int L = bClu.getInt("layer", i); if (L >= 1 && L <= 6) clu[L]++ } }
        def bt = bTraj ?: bTbTraj
        if (bt) { ev.read(bt); for (int i = 0; i < bt.getRows(); i++) { if (bt.getInt("detector", i) != 8) continue
            int L = bt.getInt("layer", i); if (L >= 1 && L <= 6) traj[L]++ } }
    }
    r.close()
    double nn = Math.max(n, 1)
    def fmt = { double[] a -> (1..6).collect { String.format("%.2f", a[it] / nn) }.join(' ') }
    // Verdict, ordered so that evidence of data always beats the absence of an upstream bank: a file
    // skimmed earlier keeps the raw bank's schema but none of its rows, and must not read as "FMT off".
    String verdict
    List<Integer> good = layers.findAll { clu[it] / nn > 0.1 }
    double trajAvg = layers.sum { traj[it] } / (nn * layers.size())
    if (bClu == null)                verdict = "NO FMT BANKS"
    else if (good.size() >= 2)       verdict = trajAvg < 0.01 ? "clusters but no FMT trajectory points" : "usable, layers ${good}"
    else if (good.size() == 1)       verdict = "only one usable layer ${good}, cannot align"
    else if (hits / nn > 0.05)       verdict = "hits but no clusters in layers ${layers}"
    else if (bAdc != null && adc / nn > 0.05 && trajAvg < 0.01)
                                     verdict = "raw FMT data but no DC tracks: the FMT engine returns before it writes anything"
    else if (bAdc != null && adc / nn > 0.05) verdict = "raw data but no hits: status or timing cuts"
    else if (bAdc != null)           verdict = "FMT OFF: only ${adc} raw channels in ${n} events, the detector was not reading out"
    else                             verdict = "NO FMT DATA: ${hits} hits, ${(int) layers.sum { clu[it] }} clusters in ${n} events," +
                                               " and no raw bank to tell whether the detector was off or the banks were dropped by an earlier skim"
    println String.format("%-34s %7d %6.1f %6.1f %8d %8.4f %8.3f   %-29s %8.2f  %s",
            fn.split('/')[-1], run, torus, solen, n, adc / nn, hits / nn, fmt(clu), trajAvg, verdict)
}
