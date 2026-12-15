# Applying `dc_v2_tables_optional.patch`

The patch touches one file, `reconstruction/dc/src/main/java/org/jlab/rec/dc/banks/HitReader.java`, so
only the DC service jar changes. Verified to apply cleanly to `/path/to/coatjava-14.2.0-src`.

## 1. Apply it

```bash
cd /path/to/coatjava-14.2.0-src
patch -p1 --dry-run < /path/to/clas12-fmt-millepede/patches/dc_v2_tables_optional.patch   # look before leaping
patch -p1           < /path/to/clas12-fmt-millepede/patches/dc_v2_tables_optional.patch
```

`patch -p1 -R < ...` puts it back. The tree is inside a git checkout, so `git diff -- reconstruction/dc`
also shows exactly what changed and `git checkout --` reverts it.

## 2. Build

The whole thing, which is slow but self-consistent:

```bash
./build-coatjava.sh          # installs into /path/to/coatjava-14.2.0-src/coatjava
```

or just the module that changed, which is a minute:

```bash
mvn -q -pl reconstruction/dc install -DskipTests
# if that fails because a dependency is not in ~/.m2, add -am to build them too
```

## 3. Put it where the job will find it

**Watch the version.** The source tree is `14.2.0-SNAPSHOT` and the deployed release is `14.2.0`, so the
jar you just built is `clas12detector-dc-14.2.0-SNAPSHOT.jar` while the one in use is
`clas12detector-dc-14.2.0.jar`. CLARA globs the whole directory, so leaving both there puts two copies
of `HitReader` on the classpath and which one wins is luck. Replace, do not add:

```bash
cd /path/to/coatjava-14.2.0/lib/services
cp clas12detector-dc-14.2.0.jar clas12detector-dc-14.2.0.jar.orig     # keep the original
cp /path/to/coatjava-14.2.0-src/reconstruction/dc/target/clas12detector-dc-14.2.0-SNAPSHOT.jar \
   clas12detector-dc-14.2.0.jar
```

The cleaner alternative is to point `COATJAVA` at the freshly built
`/path/to/coatjava-14.2.0-src/coatjava` and leave the 14.2.0 release alone.

## 4. Check it took

Run the reconstruction over a few events of a 2018 file. The two SEVERE lines about the missing tables
still appear, because the tables really are missing and `ConstantsManager` still says so, but the
NullPointerException at `HitReader:210` is gone and events come out the other end. If the exception is
still there, the old jar is still on the classpath: check for a stray
`clas12detector-dc-14.2.0-SNAPSHOT.jar` next to the replaced one, and restart any CLARA service that was
already running.

## What it costs

No TDC window cut, so spurious hits that the cut would have removed stay in, and t0 = 0 instead of a
real 120 to 150 ns per cable. For the DC that is a genuine loss of calibration. Where the values exist,
load them into CCDB instead; this patch is for when that is not possible.
