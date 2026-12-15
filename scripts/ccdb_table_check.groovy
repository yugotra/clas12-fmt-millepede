// Ask CCDB for a table exactly the way the reconstruction does, and say why it fails.
//
//   run-groovy ccdb_table_check.groovy -run 3860 [-var default] [-time "..."] table [table ...]
//   run-groovy ccdb_table_check.groovy -file data.hipo [-file more.hipo] table [table ...]
//
// With -file it reads the distinct run numbers out of RUN::config and checks every one of them, which
// is what you want before launching a job over a run list: one missing run aborts the whole thing.
//
// ConstantsManager builds a DatabaseConstantProvider(run, variation, timestamp) and calls readTable;
// anything that throws there becomes the "table not found with name" SEVERE later on. So a table can be
// missing for four different reasons and the message is the same every time:
//   * the connection points at a database that does not have it
//   * no assignment covers the run
//   * no assignment exists in that variation
//   * an assignment exists but was created after the timestamp the job is pinned to
// This prints which one it is. The DC engine forces variation "default" for its own tables
// (DCEngine.LoadTables), whatever the job's variation is.
import org.jlab.detector.calib.utils.DatabaseConstantProvider
import org.jlab.jnp.hipo4.io.HipoReader
import org.jlab.jnp.hipo4.data.*

String var = "default"; String time = null; List<String> tables = []
Set<Integer> runs = new TreeSet<>(); List<String> files = []
for (int i = 0; i < args.length; i++) {
    switch (args[i]) {
        case "-run":  runs << args[++i].toInteger(); break
        case "-file": files << args[++i]; break
        case "-var":  var = args[++i]; break
        case "-time": time = args[++i]; break
        default:      tables << args[i]
    }
}
files.each { fn ->
    def r = new HipoReader(); r.open(fn)
    def ev = new Event(); def rc = new Bank(r.getSchemaFactory().getSchema("RUN::config"))
    while (r.hasNext()) { r.nextEvent(ev); ev.read(rc); if (rc.getRows() > 0) runs << rc.getInt("run", 0) }
    r.close()
    println "read ${fn.split('/')[-1]}: runs " + runs.join(", ")
}
if (runs.isEmpty() || tables.isEmpty()) {
    System.err.println("usage: run-groovy ccdb_table_check.groovy (-run N | -file f.hipo) [-var V] [-time T] table [...]")
    System.exit(2)
}
println "connection : " + (System.getenv("CCDB_CONNECTION") ?: "(CCDB_CONNECTION unset: the JLab default is used)")
println "runs       : " + runs.join(", ")
println "variation  : $var"
println "timestamp  : " + (time ?: "(none, so the newest assignment wins)")
println ""
int bad = 0
runs.each { run ->
    println "run $run:"
    def cp = time ? new DatabaseConstantProvider(run, var, time) : new DatabaseConstantProvider(run, var)
    tables.each { t ->
        try {
            def tab = cp.readTable(t)
            println String.format("  OK      %-45s %d index entries", t, tab.getRowCount())
        } catch (Exception e) {
            println String.format("  MISSING %-45s %s", t, e.getMessage()); bad++
        }
    }
    cp.disconnect()
}
println ""
println bad == 0 ? "all tables resolve for every run listed" : "$bad lookups failed: those runs will abort the job"
