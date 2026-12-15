#!/usr/bin/env python3
"""Classify the RG-E disk-1 reconstruction frame before combining input files.

The two starts have identical translations and differ only by 180 degrees in
disk-1 rotZ. A classification is accepted only when one start has a clear,
track-correlated purity advantage on every file.
"""

import argparse
import math
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
FMT_MILLE = ROOT / "bin" / "fmt-mille"


def read_rot_z(path):
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "!")):
            continue
        fields = s.split()
        if len(fields) >= 9 and fields[1] == "1":
            return float(fields[8])
    raise ValueError(f"no disk-1 rotZ in {path}")


def read_gap_offsets(path):
    dz = {}
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "!")):
            continue
        fields = s.split()
        if len(fields) >= 9 and fields[1] in ("1", "2", "3"):
            dz[int(fields[1])] = float(fields[5])
    if set(dz) != {1, 2, 3}:
        raise ValueError(f"missing disk z offsets in {path}")
    return dz[2] - dz[1], dz[3] - dz[2]


def frame_of_table(path):
    angle = read_rot_z(path) % 360
    distance_plain = min(angle, 360 - angle)
    distance_flipped = abs(angle - 180)
    if min(distance_plain, distance_flipped) > 45:
        raise ValueError(f"disk-1 rotZ in {path} is not near either frame: {angle:.1f} deg")
    return "plain" if distance_plain < distance_flipped else "flipped"


def purity_from_summary(path):
    for line in Path(path).read_text().splitlines():
        fields = line.replace("|", " ").split()
        if len(fields) == 12 and fields[0] == "1":
            matches = int(fields[6])
            purity = float(fields[11])
            if not math.isfinite(purity):
                raise ValueError(f"disk-1 purity is not finite in {path}")
            return matches, purity
    raise ValueError(f"disk-1 summary row missing in {path}")


def count(config, table, hipo, max_events, work):
    prefix = work / "count"
    cmd = [str(FMT_MILLE), "-c", str(config), "-o", str(prefix),
           f"--align.file={table}", f"--events.max={max_events}",
           "--events.report=0", "--match.window_mm=8",
           "--csv.write=false", "--mille.textRecords=0", str(hipo)]
    with (work / "count.log").open("w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode:
        tail = (work / "count.log").read_text()[-1000:]
        raise RuntimeError(f"counting pass failed for {hipo} (exit {proc.returncode}):\n{tail}")
    return purity_from_summary(str(prefix) + "_summary.txt")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("-c", "--config", type=Path, required=True)
    ap.add_argument("--plain", type=Path, required=True)
    ap.add_argument("--flipped", type=Path, required=True)
    ap.add_argument("--align", type=Path, help="selected alignment table; reject if its frame disagrees")
    ap.add_argument("--gap-reference", type=Path, help="require --align to have gaps within 1 mm of this start")
    ap.add_argument("--choice-out", type=Path, help="write the common frame only after every file passes")
    ap.add_argument("--max-events", type=int, default=20000)
    ap.add_argument("--min-purity", type=float, default=0.20)
    ap.add_argument("--min-gap", type=float, default=0.10)
    args = ap.parse_args()
    if args.max_events <= 0:
        ap.error("--max-events must be positive")
    if frame_of_table(args.plain) != "plain" or frame_of_table(args.flipped) != "flipped":
        ap.error("--plain and --flipped tables must have the named disk-1 frames")

    chosen = set()
    with tempfile.TemporaryDirectory(prefix="fmt_frame_") as tmp:
        for i, hipo in enumerate(args.files):
            scores = {}
            for frame, table in (("plain", args.plain), ("flipped", args.flipped)):
                work = Path(tmp) / f"file{i}_{frame}"
                work.mkdir()
                scores[frame] = count(args.config, table, hipo, args.max_events, work)
            winner = max(scores, key=lambda f: scores[f][1])
            gap = scores[winner][1] - scores["flipped" if winner == "plain" else "plain"][1]
            print(f"{hipo}: plain {scores['plain'][1]:.2f} ({scores['plain'][0]} matches), "
                  f"flipped {scores['flipped'][1]:.2f} ({scores['flipped'][0]} matches) -> {winner}", flush=True)
            if scores[winner][1] < args.min_purity or gap < args.min_gap or scores[winner][0] < 100:
                raise ValueError(f"disk-1 frame is not resolved for {hipo}; increase the sample or inspect a scan")
            chosen.add(winner)
    if len(chosen) != 1:
        raise ValueError("input files use mixed disk-1 frames; fit each reconstruction convention separately")
    frame = chosen.pop()
    if args.align and frame_of_table(args.align) != frame:
        raise ValueError(f"alignment table {args.align} has the wrong disk-1 frame for these files ({frame})")
    if args.align and args.gap_reference:
        gaps, reference = read_gap_offsets(args.align), read_gap_offsets(args.gap_reference)
        if any(abs(a - b) > 1.0 for a, b in zip(gaps, reference)):
            raise ValueError(f"alignment table {args.align} does not start near the 10 mm reference gaps")
    if args.choice_out:
        args.choice_out.write_text(frame + "\n")
    print(f"common disk-1 frame: {frame}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError) as exc:
        sys.exit(f"frame check failed: {exc}")
