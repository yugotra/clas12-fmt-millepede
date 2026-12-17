#!/bin/bash
# Compile and run FieldSwitchCheck against the built jar and coatjava (CLAS12DIR must point to a coatjava with
# etc/data/magfield). Exit status 0 = all checks passed. Build first with ./build.sh.
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
COAT="${COATJAVA_JAR:-${CLAS12DIR:?set CLAS12DIR}/lib/clas/coat-libs-*.jar}"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
CP="$HERE/target/fmt-mille.jar:$(ls $COAT | head -1)"
javac --release 21 -cp "$CP" -d "$OUT" "$HERE/tests/field_switch/FieldSwitchCheck.java"
java -cp "$OUT:$CP" FieldSwitchCheck 2>&1 | grep -v "^INFO\|^[A-Z][a-z][a-z] [0-9]*, 20\|Magic number\|^Solenoid\|^Torus\|Created:"
exit "${PIPESTATUS[0]}"
