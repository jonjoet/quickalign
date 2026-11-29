#!/usr/bin/env python3
"""Scale integer bedGraph depths per million qualifying reads or by a supplied factor."""
from __future__ import annotations

import argparse
import gzip
import re
import zlib
from pathlib import Path

from qa_common import ValidationError, check_bgzf_eof, gzip_writer, run_cli

_COUNTS = r"([0-9]+) \+ [0-9]+"
_PERCENT = r"(?:[0-9]+\.[0-9]+%|N/A)"
_PRIMARY_LINES = {
    "primary mapped": re.compile(rf"{_COUNTS} primary mapped \({_PERCENT} : {_PERCENT}\)"),
    "primary duplicates": re.compile(rf"{_COUNTS} primary duplicates"),
}
_DEPTH_ROW = re.compile(rb"([^\s]+\t([0-9]+)\t([0-9]+))\t(-?[0-9]+)\n")
_DECIMAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def qualifying_reads(text: str, track: str) -> int:
    counts = {}
    for label, pattern in _PRIMARY_LINES.items():
        lines = [line for line in text.splitlines() if label in line]
        match = pattern.fullmatch(lines[0]) if len(lines) == 1 else None
        if match is None:
            raise ValidationError(f"{track}: expected exactly one valid flagstat {label} line")
        try:
            counts[label] = int(match[1])
        except ValueError as exc:
            raise ValidationError(f"{track}: invalid flagstat {label} count") from exc
    if counts["primary duplicates"]:
        raise ValidationError(f"{track}: {counts['primary duplicates']} QC-passed primary duplicates in flagstat")
    return counts["primary mapped"]


def check_scale_factor(value: object, track: str) -> float:
    if type(value) not in (int, float) or not 1e-12 <= value <= 1e12:
        raise ValidationError(f"{track}: scale_factor {value!r} must be a number from 1e-12 to 1e12")
    return float(value)


def scale(bedgraph: Path, output: Path, n: int | None, track: str, *, factor: float | None = None) -> None:
    try:
        with bedgraph.open("rb") as raw:
            header = raw.peek(16)
            if not header:
                raise ValidationError(f"{track}: empty gzip file {bedgraph}")
            # Pinned mosdepth puts the BC subfield first in the gzip extra fields.
            if header[12:16] == b"BC\x02\x00" and header[:3] == b"\x1f\x8b\x08" and header[3] & 4:
                check_bgzf_eof(raw, f"{track}: {bedgraph}")
            with gzip.GzipFile(fileobj=raw) as source, gzip_writer(output, compresslevel=1) as dest:
                for number, row in enumerate(source, 1):
                    match = _DEPTH_ROW.fullmatch(row)
                    try:
                        if match is None or int(match[2]) >= int(match[3]):
                            raise ValueError
                        depth = int(match[4])
                        if factor is not None:
                            score = repr(depth * factor).encode() if depth else b"0"
                        else:
                            score = repr(depth * 1_000_000 / n).encode() if n and depth else b"0"
                    except (ValueError, OverflowError) as exc:
                        raise ValidationError(f"{track}: invalid integer depth row {number} in {bedgraph}") from exc
                    dest.write(match[1] + b"\t" + score + b"\n")
    except ValidationError:
        output.unlink(missing_ok=True)
        raise
    except (OSError, EOFError, zlib.error) as exc:
        output.unlink(missing_ok=True)
        raise ValidationError(f"{track}: cannot scale {bedgraph}: {exc}") from exc


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--track", required=True)
    scaling = parser.add_mutually_exclusive_group(required=True)
    scaling.add_argument("--flagstat", type=Path)
    scaling.add_argument("--factor")
    parser.add_argument("--bedgraph", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.factor is not None:
        value = float(args.factor) if _DECIMAL.fullmatch(args.factor) else args.factor
        factor = check_scale_factor(value, args.track)
        scale(args.bedgraph, args.output, None, args.track, factor=factor)
        return 0
    try:
        report = args.flagstat.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as exc:
        raise ValidationError(f"{args.track}: cannot read flagstat {args.flagstat}: {exc}") from exc
    scale(args.bedgraph, args.output, qualifying_reads(report, args.track), args.track)
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
