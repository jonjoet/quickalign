#!/usr/bin/env python3
"""Fail-closed FASTQ structure and mate-pairing check for one read group."""
from __future__ import annotations

import argparse
import gzip
import itertools
import json
import zlib
from collections.abc import Iterator
from pathlib import Path

from qa_common import ValidationError, run_cli


def _open_binary(path: Path):
    return gzip.open(path, "rb") if path.name.lower().endswith(".gz") else path.open("rb")


def _check_record(path: Path, lines: list[bytes], last_line: int) -> bytes:
    header, sequence, separator, quality = lines
    if not header.startswith(b"@"):
        raise ValidationError(f"FASTQ {path.name} line {last_line - 3}: header does not begin with '@'")
    if not header[1:].split(None, 1):
        raise ValidationError(f"FASTQ {path.name} line {last_line - 3}: empty read identifier")
    try:
        normalize_mate_name(header)  # every record, single-end too, as quickalign 0.1.0 _validated_record did
    except ValidationError as exc:
        raise ValidationError(f"FASTQ {path.name} line {last_line - 3}: {exc}") from exc
    if not separator.startswith(b"+"):
        raise ValidationError(f"FASTQ {path.name} line {last_line - 1}: separator does not begin with '+'")
    if len(sequence) != len(quality):
        raise ValidationError(f"FASTQ {path.name} line {last_line}: sequence and quality lengths differ")
    return header


def iter_headers(path: Path) -> Iterator[bytes]:
    """Yield each record's header; raise on malformed, truncated or corrupt input."""
    try:
        with _open_binary(path) as handle:
            record: list[bytes] = []
            saw_blank = False
            for line_number, raw in enumerate(handle, 1):
                line = raw.rstrip(b"\r\n")
                if not record and not line:
                    saw_blank = True
                    continue
                if saw_blank:
                    raise ValidationError(f"FASTQ {path.name} line {line_number}: blank lines between records")
                record.append(line)
                if len(record) == 4:
                    yield _check_record(path, record, line_number)
                    record = []
            if record:
                raise ValidationError(f"FASTQ {path.name} ends inside a record (truncated input?)")
    except ValidationError:
        raise
    except (OSError, EOFError, zlib.error) as exc:
        raise ValidationError(f"Could not read FASTQ {path.name}: {exc}") from exc


def normalize_mate_name(header: bytes) -> tuple[bytes, int | None]:
    """Return the conservative template name and optional mate number (quickalign 0.1.0 rule)."""
    parts = header[1:].rstrip(b"\r\n").split(None, 1)
    name = parts[0]
    mate: int | None = None
    if name.endswith((b"/1", b"/2")):
        mate = int(chr(name[-1]))
        name = name[:-2]
    if len(parts) == 2:
        field = parts[1].split(b":", 1)[0]
        if field in (b"1", b"2"):
            whitespace_mate = int(field)
            if mate is not None and mate != whitespace_mate:
                raise ValidationError("FASTQ header has conflicting mate designators")
            mate = whitespace_mate
    return name, mate


def _require_mates(h1: bytes, h2: bytes, name: str, pair_number: int, previous: bytes | None) -> bytes:
    """Check one pair and return its template name. A pair may not repeat the previous pair's name: minimap2
    groups a fragment by name, so two such pairs would become one four-read fragment with wrong mate flags."""
    name1, mate1 = normalize_mate_name(h1)
    name2, mate2 = normalize_mate_name(h2)
    if name1 != name2 or (mate1 is not None and mate1 != 1) or (mate2 is not None and mate2 != 2):
        raise ValidationError(f"Read pair {pair_number} in {name} has incompatible mate identifiers")
    if name1 == previous:
        raise ValidationError(f"Read pairs {pair_number - 1} and {pair_number} in {name} have the same read name")
    return name1


def check_single(path: Path) -> dict:
    count = sum(1 for _ in iter_headers(path))
    if count == 0:
        raise ValidationError(f"FASTQ {path.name} has no reads")
    return {"records": count}


def check_paired(read1: Path, read2: Path, name: str) -> dict:
    pairs = 0
    previous = None
    for h1, h2 in itertools.zip_longest(iter_headers(read1), iter_headers(read2)):
        if h1 is None or h2 is None:
            raise ValidationError(f"Paired FASTQ files for {name} have unequal record counts")
        pairs += 1
        previous = _require_mates(h1, h2, name, pairs, previous)
    if pairs == 0:
        raise ValidationError(f"Paired input for {name} has no reads")
    return {"records": 2 * pairs, "pairs": pairs}


def check_interleaved(read1: Path, name: str) -> dict:
    headers = iter_headers(read1)
    pairs = 0
    previous = None
    for h1 in headers:
        h2 = next(headers, None)
        if h2 is None:
            raise ValidationError(f"Interleaved FASTQ for {name} has an odd record count")
        pairs += 1
        previous = _require_mates(h1, h2, name, pairs, previous)
    if pairs == 0:
        raise ValidationError(f"Interleaved input for {name} has no reads")
    return {"records": 2 * pairs, "pairs": pairs}


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layout", choices=("single", "paired", "interleaved"), required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument("--read1", type=Path, required=True)
    parser.add_argument("--read2", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if (args.layout == "paired") != (args.read2 is not None):
        raise ValidationError(f"layout {args.layout!r} requires --read2" if args.layout == "paired"
                              else f"layout {args.layout!r} does not take --read2")
    if args.layout == "single":
        report = check_single(args.read1)
    elif args.layout == "paired":
        report = check_paired(args.read1, args.read2, args.name)
    else:
        report = check_interleaved(args.read1, args.name)
    args.out.write_text(json.dumps(report, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
