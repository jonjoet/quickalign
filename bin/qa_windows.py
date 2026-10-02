#!/usr/bin/env python3
"""Write one reference's density windows as BED (0-based, half-open), in contig order.

A contig of at most WINDOW_BP is one window. A longer contig gets WINDOW_BP + WINDOW_STEP_BP windows every
WINDOW_STEP_BP, clipped at its end, so every WINDOW_BP view lies inside one window and a window's count never
undercounts a view. WINDOW_COUNTS and DISPLAY_LEVEL count records over these windows (bin/qa_window_counts.py).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from qa_common import WINDOW_BP, WINDOW_STEP_BP, ValidationError, run_cli


def windows(contigs: list[tuple[str, int]]) -> list[tuple[str, int, int]]:
    rows: list[tuple[str, int, int]] = []
    for name, length in contigs:
        if length < 1:
            raise ValidationError(f"Contig {name!r} has no bases")
        if length <= WINDOW_BP:
            rows.append((name, 0, length))
            continue
        for start in range(0, length - WINDOW_BP + 1, WINDOW_STEP_BP):
            rows.append((name, start, min(start + WINDOW_BP + WINDOW_STEP_BP, length)))
    return rows


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", type=Path, required=True, help="contigs.json from PREPARE_REFERENCE")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    contigs = [(str(name), int(length)) for name, length in json.loads(args.contigs.read_text(encoding="utf-8"))]
    args.out.write_text("".join(f"{name}\t{start}\t{end}\n" for name, start, end in windows(contigs)), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
