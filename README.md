# clas12-fmt-millepede

Track-based alignment of the CLAS12 Forward Micromegas Tracker (FMT) disks with
[Millepede-II](https://gitlab.desy.de/claus.kleinwort/millepede-ii).

`fmt-mille` reads reconstructed HIPO files, matches FMT clusters to the drift-chamber (DC) track
extrapolated to each disk, and writes Millepede-II binary records. `pede` solves for the disk
constants, and small Python scripts turn the solution into a CCDB `/geometry/fmt/alignment` text
table and the starting point of the next iteration. One pass over 400k events takes about 5 s, so
the alignment is iterated automatically instead of scanning parameters by hand.

The constants this tool produces are research results. Nothing here deploys to CCDB.

## Layout

```
build.sh, bin/fmt-mille     build (javac against coat-libs) and launcher
src/main/java/org/clas/fmt/mille/
   FmtGeometry       replica of the coatjava FMTFactory transform, plane intersections, numerical derivatives
   Aligner           event loop: cluster matching, residuals, Millepede records, monitoring
   HipoEventProvider REC::Traj / TimeBasedTrkg / field-swum track sources, FMT::Clusters
   ToyEventProvider  toy simulation for closure tests
   MilleWriter       Millepede-II C-binary writer (byte compatible with Mille.cc)
   LocalFit, Swimmer, Config, AlignmentConstants, Main, Track, TrackLine, Cluster, EventProvider
scripts/
   run_alignment.sh     iterative driver: fmt-mille -> make_steer -> pede -> pede_to_ccdb
   make_steer.py        pede steering file from the config and the label table
   pede_to_ccdb.py      millepede.res -> CCDB text table (+ DC-sector nuisance file)
   plot_residuals.py    monitoring plots from the residual CSV
   average_align.py     equal-weight average of alignment tables, spread as a systematic
   check_disk1_frame.py classify the disk-1 frame of a reconstruction before combining files
   fmt_refit_vertex.groovy, vertex_compare.py, vertex_paired.py   independent validation: FMT-refit vertex width
   check_fmt_content.groovy, skim_fmt_alignment.groovy, event_span.groovy   input checks and skimming
   ccdb_table_check.groovy   which CCDB tables a run resolves
config/    run-group configs (RG-A spring 2018, RG-D fall 2023, RG-E spring 2024, zero-field, toy) and starting tables
patches/   optional coatjava patch (DC v2 tables made optional), with how to apply it
tests/     unit tests of the CCDB converter and the table averaging
docs/METHOD.md   geometry, Millepede model, gauge choices, matching, validation
```

## Requirements

* JDK 21 (coatjava 14.x class files; JDK 25 breaks coatjava's Groovy) and a coatjava
  installation (`COATJAVA` or `CLAS12DIR`; default `$HOME/coatjava-14.2.0`).
* `pede` from Millepede-II (`PEDE=/path/to/pede`), and Python 3 with numpy and matplotlib for plots.
* CCDB: `export CCDB_CONNECTION=sqlite:////path/to/ccdb.sqlite` (four slashes), or set
  `FMT_CCDB_SQLITE=/path/file.sqlite` for the launcher. On the farm the default MySQL server is used.
* Input HIPO files with `FMT::Clusters` and either `REC::Particle/REC::Track/REC::Traj`
  (source `rec`), or `TimeBasedTrkg::TBTracks/Trajectory` (source `tb`), or a track bank plus field
  maps (source `swim`).

## Quick start

Toy closure (no data needed; checks that the whole chain runs and recovers injected constants; the driver prints the
fitted constants at the end, to compare with the injected values in `config/toy.properties`):

```bash
./build.sh
export PEDE=/path/to/millepede-ii/pede
scripts/run_alignment.sh -c config/toy.properties -w work/toy -n 3 toy:30000
```

Field-on three-disk fit of real data. Use a starting table with vetted spacing and a
`*_rigid10mm.properties` config; these require `-a` and keep both gaps fixed while the stack moves in z.
Check the disk-1 frame of each reconstruction first (`scripts/check_disk1_frame.py`, see `docs/METHOD.md`).

```bash
export FMT_CCDB_SQLITE=/path/to/ccdb.sqlite PEDE=/path/to/millepede-ii/pede
scripts/run_alignment.sh -c config/rgd_fall2023_rigid10mm.properties -w work/rgd_rigid10 -n 8 \
    -s 12,10,8,6,5,4,4,4 -a config/rgd_rigid10mm_flipped.txt /path/to/run.hipo
python3 scripts/plot_residuals.py work/rgd_rigid10/it8_residuals.csv
```

Per iteration `itN` the work directory receives `itN.bin` (Millepede binary), `itN_labels.txt`,
`itN_align_in.txt` (constants used for the predictions), `steer_itN.txt`, `itN.res`/`itN.log` (pede),
`itN_corrections.txt` (old, delta, error, new per parameter), `itN_align_out.txt` (CCDB format, input
of the next iteration), `itN_nuisance.txt` (DC-sector track corrections), `itN_residuals.csv` and
`itN_summary.txt`. `-s` gives the matching window per iteration, `-x --key=value` (repeatable) overrides any config
key, `-p` adds pede settings, `-a/-u` start from previous constants/nuisance files. A single pass is
`bin/fmt-mille -c cfg -o prefix [--key=value] files`. Use a fresh work directory for every driver
run: it refuses to overwrite iteration outputs. The converter checks every floated label before it
updates the constants.

Run the tests with `python3 -m unittest discover -s tests`. The swimmer's field switching (torus and solenoid scales
following each event, in one JVM) is checked separately; it needs coatjava and its field maps and exits with status 0
when all checks pass: `COATJAVA=/path/to/coatjava tests/field_switch/run_check.sh` (it also needs a JDK 21 or newer, as
`build.sh` does). It covers the scale and shift handling of one Swimmer; the per-event call in the Hipo reader was checked
once by hand: one job over a torus-negative and a torus-positive file (`track.source=swim`, either file order) gives
exactly the residual rows of the two separate jobs, and the log shows the single field change. Both files have the same
solenoid sign and the FMT plane does not feel the torus sign, so this shows that the call fires and breaks nothing, not
that a missed switch would be visible. The field state is global to the JVM: use one Swimmer per job.
A second check of the same kind compares the vertex-to-FMT covariance transport with a Monte Carlo (`tests/vcov_toy/run_check.sh`, prototype branch).

## Caveats

* The fitted disk z depends on the torus polarity, because a polarity-odd tracking bias in the DC is
  absorbed along the weak dilation direction of the disk stack. See "Polarity" in `docs/METHOD.md`
  before using constants from a single run.
* Vertex widths measure consistency with the DC reference, not absolute geometry.
* `patches/dc_v2_tables_optional.patch` is a local workaround that lets coatjava 14.2.0 reconstruct
  2018 (RG-A) data whose CCDB lacks the DC v2 tables. Skip it if your CCDB has them.

## License

MIT, see `LICENSE`.
