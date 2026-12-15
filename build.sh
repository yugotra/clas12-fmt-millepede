#!/bin/bash
# Build fmt-mille against the coatjava jar (no network needed).
#   COATJAVA : coatjava installation (default: $CLAS12DIR, else $HOME/coatjava-14.2.0)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
COATJAVA="${COATJAVA:-${CLAS12DIR:-$HOME/coatjava-14.2.0}}"
JAR=$(ls "$COATJAVA"/lib/clas/coat-libs-*.jar | head -1)
[ -f "$JAR" ] || { echo "coat-libs jar not found under $COATJAVA/lib/clas"; exit 1; }
if [ -z "$JAVA_HOME" ] && [ -x /usr/libexec/java_home ]; then
  JAVA_HOME=$(/usr/libexec/java_home -v 21 2>/dev/null || true)
fi
JAVAC="${JAVA_HOME:+$JAVA_HOME/bin/}javac"
JARTOOL="${JAVA_HOME:+$JAVA_HOME/bin/}jar"
mkdir -p "$HERE/target/classes"
"$JAVAC" --release 21 -Xlint:-options -cp "$JAR" -d "$HERE/target/classes" $(find "$HERE/src/main/java" -name '*.java')
"$JARTOOL" cf "$HERE/target/fmt-mille.jar" -C "$HERE/target/classes" .
echo "built $HERE/target/fmt-mille.jar (against $JAR)"
