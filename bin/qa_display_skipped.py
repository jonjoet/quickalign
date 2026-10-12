#!/usr/bin/env python3
"""Record skipped display levels for one track (DISPLAY_SKIPPED, --skip_display_tracks).

Reads the track's window counts (WINDOW_COUNTS: contig, start, end, count, in BED order) and writes one
<track>.<tag>.level.tsv per target with status "skipped" and the densest window. No BAM is read and nothing is
sampled; the records keep the bundle's display policy complete.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

from qa_common import SAFE_TOKEN, ValidationError, level_tag, run_cli
from qa_window_counts import densest


def read_counts(path: Path) -> list[tuple[str, int, int, int]]:
    """Window-count rows, checked: four fields, each contig contiguous, starts increasing within a contig."""
    rows: list[tuple[str, int, int, int]] = []
    seen: set[str] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if len(fields) != 4 or not fields[0] or any(not re.fullmatch(r"[0-9]+", field) for field in fields[1:]):
            raise ValidationError(f"Malformed window count line: {line!r}")
        name, start, end, count = fields[0], int(fields[1]), int(fields[2]), int(fields[3])
        if start >= end:
            raise ValidationError(f"Invalid window extent: {line!r}")
        if rows and rows[-1][0] == name:
            if start <= rows[-1][1]:
                raise ValidationError(f"Duplicate or out-of-order window: {line!r}")
        elif name in seen:
            raise ValidationError(f"Out-of-order contig in window counts: {name!r}")
        seen.add(name)
        rows.append((name, start, end, count))
    if not rows:
        raise ValidationError("Skipped display levels need nonempty window counts")
    return rows


def skipped(counts: Path, track: str, targets: list[int], ceiling: int, seed: int, out: Path) -> None:
    if not SAFE_TOKEN.fullmatch(track):
        raise ValidationError(f"Unsafe track ID for skipped display levels: {track!r}")
    if not targets or len(set(targets)) != len(targets) or any(not 0 < target < ceiling for target in targets) \
            or seed < 0:
        raise ValidationError("Invalid display policy for skipped display levels")
    contig, start, end, count = densest(read_counts(counts))
    out.mkdir(parents=True, exist_ok=True)
    for target in targets:
        (out / f"{track}.{level_tag(target)}.level.tsv").write_text(
            f"track_id\t{track}\ntarget\t{target}\nceiling\t{ceiling}\nseed\t{seed}\n"
            f"source_contig\t{contig}\nsource_start\t{start}\nsource_end\t{end}\nsource_count\t{count}\n"
            "status\tskipped\n", encoding="utf-8")


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--counts", type=Path, required=True, help="the track's windows.tsv (WINDOW_COUNTS)")
    parser.add_argument("--track", required=True)
    parser.add_argument("--targets", required=True, help="comma-separated --display_targets, in order")
    parser.add_argument("--ceiling", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True, help="directory for the level records")
    args = parser.parse_args(argv)
    if not re.fullmatch(r"[0-9]+(?:,[0-9]+)*", args.targets):
        raise ValidationError(f"Invalid display targets for skipped display levels: {args.targets!r}")
    skipped(args.counts, args.track, [int(target) for target in args.targets.split(",")], args.ceiling, args.seed,
            args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
