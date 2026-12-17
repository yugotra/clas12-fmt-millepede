#!/bin/bash
# Compile and run FieldSwitchCheck against the built jar and coatjava. Build first with ./build.sh. Exit status 0 =
# all checks passed. Environment as in build.sh and bin/fmt-mille:
#   COATJAVA : coatjava installation (default: $CLAS12DIR, else $HOME/coatjava-14.2.0); needs etc/data/magfield
#   JAVA_HOME: a JDK 21 or newer (default: the one macOS reports for 21)
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
COATJAVA="${COATJAVA:-${CLAS12DIR:-$HOME/coatjava-14.2.0}}"
export CLAS12DIR="${CLAS12DIR:-$COATJAVA}"   # coatjava finds its field maps through this
JAR=$(ls "$COATJAVA"/lib/clas/coat-libs-*.jar | head -1)
[ -f "$JAR" ] || { echo "coat-libs jar not found under $COATJAVA/lib/clas"; exit 1; }
if [ -z "$JAVA_HOME" ] && [ -x /usr/libexec/java_home ]; then
  JAVA_HOME=$(/usr/libexec/java_home -v 21 2>/dev/null || true)
fi
JAVAC="${JAVA_HOME:+$JAVA_HOME/bin/}javac"
JAVA="${JAVA_HOME:+$JAVA_HOME/bin/}java"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
CP="$HERE/target/fmt-mille.jar:$JAR"
"$JAVAC" --release 21 -Xlint:-options -cp "$CP" -d "$OUT" "$HERE/tests/field_switch/FieldSwitchCheck.java"
"$JAVA" -cp "$OUT:$CP" FieldSwitchCheck 2>&1 | grep -v "^INFO\|^[A-Z][a-z][a-z] [0-9]*, 20\|Magic number\|^Solenoid\|^Torus\|Created:"
exit "${PIPESTATUS[0]}"
