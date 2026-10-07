#!/usr/bin/env python3
"""Record explicitly skipped display levels from canonical window counts; never read a BAM."""
import argparse
import re
import sys
from pathlib import Path
from qa_common import ValidationError, level_tag, run_cli


def skipped(counts, track, targets, ceiling, seed, out):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", track):
        raise ValidationError("Invalid skipped display track ID")
    if not targets or len(set(targets)) != len(targets) or any(t <= 0 or t >= ceiling for t in targets) or seed < 0:
        raise ValidationError("Invalid skipped display policy")
    best = None
    seen = set()
    contig = None
    previous_start = -1
    for line in counts.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if len(fields) != 4 or not fields[0] or any(not re.fullmatch(r"[0-9]+", f) for f in fields[1:]):
            raise ValidationError("Malformed skipped display window counts")
        name, start, end, count = fields[0], *map(int, fields[1:])
        if start >= end:
            raise ValidationError("Invalid skipped display window extent")
        if name != contig:
            if name in seen:
                raise ValidationError("Out-of-order skipped display contig")
            seen.add(name)
            contig, previous_start = name, -1
        if start <= previous_start:
            raise ValidationError("Duplicate or out-of-order skipped display window")
        previous_start = start
        if best is None or count > best[3]:
            best = (name, start, end, count)
    if best is None:
        raise ValidationError("Skipped display requires nonempty window counts")
    out.mkdir(parents=True, exist_ok=True)
    for target in targets:
        fields = dict(track_id=track, status="skipped", target=target, ceiling=ceiling, seed=seed,
                      source_contig=best[0], source_start=best[1], source_end=best[2], source_count=best[3])
        (out / f"{track}.{level_tag(target)}.level.tsv").write_text(
            "".join(f"{key}\t{value}\n" for key, value in fields.items()), encoding="utf-8")


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--counts', type=Path, required=True)
    parser.add_argument('--track', required=True)
    parser.add_argument('--targets', required=True)
    parser.add_argument('--ceiling', type=int, required=True)
    parser.add_argument('--seed', type=int, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    if not re.fullmatch(r"[0-9]+(?:,[0-9]+)*", args.targets):
        raise ValidationError("Invalid skipped display targets")
    skipped(args.counts, args.track, list(map(int, args.targets.split(','))), args.ceiling, args.seed, args.out)
    return 0


if __name__ == '__main__':
    sys.exit(run_cli(main))
