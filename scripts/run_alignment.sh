#!/bin/bash
# Iterative FMT alignment: fmt-mille -> pede -> updated constants, repeated.
#
# usage: run_alignment.sh -c config.properties -w workdir [-n NITER] [-a align0.txt] [-u nuisance0.txt]
#                         [-x "--key=value"]... [-p "pede.key=value"]... file1.hipo [file2.hipo ...]
#   -a  starting alignment constants (CCDB text format); default: CCDB values of the run/variation
#   -u  starting DC-sector nuisance offsets (from a previous run)
#   -x  extra fmt-mille option (repeatable);  -p  extra pede steering setting (repeatable)
#   -s  matching window schedule in mm, one value per iteration, last value repeats (e.g. "12,10,8,6,4")
#   -b  cap each input file at this many events (events.maxPerFile), so that samples of different length,
#       typically the two torus polarities, contribute equally; the polarity-odd bias on dZ cancels only
#       when they do. For an exact equal weighting, fit the polarities separately and average the
#       constants with scripts/average_align.py.
# The starting constants (-a, else the CCDB values of iteration 1) are also the reference geometry
# for the soft z-stack constraint (pede.softZ).
set -e
HERE="$(cd "$(dirname "$0")/.." && pwd)"
PEDE="${PEDE:-pede}"
NITER=2; CFG=""; WORK=""; ALIGN=""; NUIS=""; XOPTS=(); POPTS=(); SCHED=""
while getopts "c:w:n:a:u:x:p:s:b:" opt; do
  case $opt in
    c) CFG=$OPTARG;; w) WORK=$OPTARG;; n) NITER=$OPTARG;; a) ALIGN=$OPTARG;; u) NUIS=$OPTARG;;
    x) XOPTS+=("$OPTARG");; p) POPTS+=(--set "$OPTARG");; s) SCHED=$OPTARG;;
    b) XOPTS+=("--events.maxPerFile=$OPTARG");; *) exit 2;;
  esac
done
shift $((OPTIND-1))
FILES=("$@")
# forward fmt-mille key=value overrides to the steering generator too (labels.*, pede.*)
for o in "${XOPTS[@]}"; do case "$o" in --labels.*=*|--pede.*=*|--nuisance.*=*) POPTS+=(--set "${o#--}");; esac; done
[ -n "$CFG" ] && [ -n "$WORK" ] && [ ${#FILES[@]} -gt 0 ] || { echo "usage: $0 -c config -w workdir [-n N] [-a align] [-u nuisance] [-x opt]... files..."; exit 2; }
CFG=$(cd "$(dirname "$CFG")" && pwd)/$(basename "$CFG")
if grep -Eiq '^[[:space:]]*workflow\.requireAlignFile[[:space:]]*=[[:space:]]*(true|yes|1)([[:space:]#!]|$)' "$CFG" && [ -z "$ALIGN" ]; then
  echo "this config requires an explicit starting alignment table (-a) so rigidZ preserves a vetted gap" >&2
  exit 2
fi
mkdir -p "$WORK"
[ -n "$ALIGN" ] && ALIGN=$(cd "$(dirname "$ALIGN")" && pwd)/$(basename "$ALIGN")
[ -n "$NUIS" ]  && NUIS=$(cd "$(dirname "$NUIS")" && pwd)/$(basename "$NUIS")
ABSFILES=(); for f in "${FILES[@]}"; do
  case "$f" in toy:*) ABSFILES+=(--toy "${f#toy:}");; *) ABSFILES+=("$(cd "$(dirname "$f")" && pwd)/$(basename "$f")");; esac
done
cd "$WORK"
# Keep every run's table lineage unambiguous. Reusing a work directory could leave
# old itN outputs visible after a failed rerun, even when the new solve stops safely.
for it in $(seq 1 "$NITER"); do
  if [ -e "it${it}.bin" ] || [ -e "it${it}.res" ] || [ -e "it${it}_align_out.txt" ]; then
    echo "work directory already contains iteration $it outputs: $PWD (choose a fresh -w directory)" >&2
    exit 2
  fi
done
REF="$ALIGN"          # reference geometry for pede.softZ: the starting constants
for it in $(seq 1 "$NITER"); do
  P=it$it
  echo "================ iteration $it ================"
  OPTS=("${XOPTS[@]}")
  if [ -n "$SCHED" ]; then
    IFS=',' read -r -a WS <<< "$SCHED"
    idx=$((it-1)); [ $idx -ge ${#WS[@]} ] && idx=$((${#WS[@]}-1))
    OPTS+=("--match.window_mm=${WS[$idx]}")
    echo "matching window: ${WS[$idx]} mm"
  fi
  [ -n "$ALIGN" ] && OPTS+=("--align.file=$ALIGN")
  [ -n "$NUIS" ]  && OPTS+=("--nuisance.file=$NUIS")
  "$HERE/bin/fmt-mille" -c "$CFG" -o "$P" "${OPTS[@]}" "${ABSFILES[@]}" > "$P.out" 2>&1 || { tail -20 "$P.out"; exit 1; }
  sed -n '/summary:/,$p' "$P.out"
  [ -z "$REF" ] && REF="$PWD/${P}_align_in.txt"
  python3 "$HERE/scripts/make_steer.py" -c "$CFG" -l "${P}_labels.txt" -b "$P.bin" -o "steer_$P.txt" --ref "$REF" "${POPTS[@]}"
  # pede writes fixed names in its current directory. Give each invocation a fresh
  # directory so an earlier millepede.res can never be mistaken for this solve.
  PEDE_DIR=$(mktemp -d "$PWD/pede_${P}.XXXXXX")
  if (cd "$PEDE_DIR" && "$PEDE" "$PWD/../steer_$P.txt") > "pede_$P.log" 2>&1; then
    :
  else
    rc=$?
    echo "pede failed in iteration $it (exit $rc); see $PWD/pede_$P.log and $PEDE_DIR" >&2
    exit "$rc"
  fi
  if [ ! -s "$PEDE_DIR/millepede.res" ] || [ ! -s "$PEDE_DIR/millepede.log" ]; then
    echo "pede produced no complete result in iteration $it; see $PWD/pede_$P.log and $PEDE_DIR" >&2
    exit 1
  fi
  cp "$PEDE_DIR/millepede.res" "$P.res"; cp "$PEDE_DIR/millepede.log" "$P.log"
  grep -A2 'Sum(Chi' "$P.log" | tail -1 | sed 's/^ *= */chi2\/ndf (pede) = /'
  NU=(); [ -n "$NUIS" ] && NU=(--nuisance "$NUIS")
  python3 "$HERE/scripts/pede_to_ccdb.py" -r "$P.res" -l "${P}_labels.txt" -a "${P}_align_in.txt" -o "$P" --steer "steer_$P.txt" "${NU[@]}"
  ALIGN="$PWD/${P}_align_out.txt"
  [ -f "${P}_nuisance.txt" ] && NUIS="$PWD/${P}_nuisance.txt"
done
echo "final constants: $ALIGN"
if [ -n "$NUIS" ]; then echo "final DC-sector nuisance: $NUIS"; fi
