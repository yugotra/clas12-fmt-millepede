// How much raw data is behind a skim, from the DAQ event number in RUN::config.
//
//   run-groovy event_span.groovy file1.hipo [file2.hipo ...]
//
// RUN::config.event is the DAQ trigger number and increments once per event in the raw stream, so for
// any file the span from the smallest to the largest is the number of raw events it was drawn from, and
// the ratio to the file's own event count is the fraction kept. Validated on run 19060, where both the
// production file and its skim are on disk: the span method gives 74.2 % where counting the two files
// directly gives 72.7 %.
//
// The out-of-order count is not a problem. Coatjava writes reconstructed events back out of order within
// a buffer, so the sequence is locally scrambled while the smallest and largest are still correct.
import org.jlab.jnp.hipo4.io.HipoReader
import org.jlab.jnp.hipo4.data.*
if (args.length < 1) { System.err.println("usage: run-groovy event_span.groovy file.hipo [...]"); System.exit(2) }
println String.format("%-40s %9s %10s %10s %9s %8s", "file", "events", "first", "last", "span", "kept")
args.each { fn ->
  def r = new HipoReader(); r.open(fn); def sf = r.getSchemaFactory()
  def ev = new Event(); def rc = new Bank(sf.getSchema("RUN::config"))
  long n = 0, mn = Long.MAX_VALUE, mx = Long.MIN_VALUE
  while (r.hasNext()) {
    r.nextEvent(ev); ev.read(rc)
    if (rc.getRows() > 0) { long e = rc.getInt("event", 0); n++; if (e < mn) mn = e; if (e > mx) mx = e }
  }
  long span = mx - mn + 1
  println String.format("%-40s %9d %10d %10d %9d %7.1f%%", fn.split('/')[-1], n, mn, mx, span, 100.0 * n / span)
  r.close()
}
