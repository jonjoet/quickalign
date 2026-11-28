#!/usr/bin/env python3
"""Shared helpers for quickalign bin/ scripts (standard library only)."""
from __future__ import annotations

import gzip
import math
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import BinaryIO

MAX_CONTIG_LENGTH = 1 << 29
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
SAFE_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
# The built-in annotation ID and the prefix of the all-samples coverage IDs.
RESERVED_TRACK_IDS = frozenset({"annotation", "overlay"})
# Density windows for display sampling (bin/qa_windows.py, bin/qa_bundle.py): a contig of at most WINDOW_BP is
# one window; longer contigs get WINDOW_BP + WINDOW_STEP_BP windows every WINDOW_STEP_BP, so every WINDOW_BP view
# lies inside one window. WINDOW_BP is also the default view's maximum span.
WINDOW_BP = 100_000
WINDOW_STEP_BP = 10_000


class ValidationError(Exception):
    """Invalid input; reported as one line on stderr with exit status 1."""


def safe_id(value: str, *, default: str = "track") -> str:
    """Stable identifier for read groups and filenames (quickalign 0.1.0 rule)."""
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "-", value.strip()).strip("-._").lower()
    return cleaned or default


def level_tag(target: int) -> str:
    """Display level tag for file names and track IDs (1000000 -> 1M, 2500000 -> 2500k, 500000 -> 500k, 40 -> 40).

    A tag never contains a dot, so "<track_id>.<tag>" splits at its last dot and names stay unique even when
    track IDs contain dots. subworkflows/local/utils_quickalign levelTag() must agree; tests/functions.sh checks it.
    """
    if target % 1_000_000 == 0:
        return f"{target // 1_000_000}M"
    if target % 1000 == 0:
        return f"{target // 1000}k"
    return str(target)


def track_ids(labels: list[str]) -> list[str]:
    """Deterministic, collision-free IDs in input order; RESERVED_TRACK_IDS are never allocated."""
    used: set[str] = set(RESERVED_TRACK_IDS)
    result: list[str] = []
    for label in labels:
        base = safe_id(label)
        candidate, suffix = base, 2
        while candidate in used:
            candidate = f"{base}-{suffix}"
            suffix += 1
        used.add(candidate)
        result.append(candidate)
    return result


def open_text(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("rt", encoding="utf-8", newline="")


def gzip_writer(path: Path, *, compresslevel: int) -> gzip.GzipFile:
    return gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0)


def check_bgzf_eof(raw: BinaryIO, label: str) -> None:
    """Require the terminal BGZF block and rewind for decompression."""
    if raw.seek(0, 2) < len(BGZF_EOF):
        raise ValidationError(f"{label}: missing BGZF EOF marker")
    raw.seek(-len(BGZF_EOF), 2)
    if raw.read() != BGZF_EOF:
        raise ValidationError(f"{label}: missing BGZF EOF marker")
    raw.seek(0)


def validate_gff_fields(fields: list[str], line_number: int) -> None:
    """Validate GFF score, strand, and phase without changing attributes."""
    score = fields[5]
    if score != ".":
        try:
            if not math.isfinite(float(score)):
                raise ValueError
        except ValueError as exc:
            raise ValidationError(f"Annotation line {line_number} has an invalid score") from exc
    if fields[6] not in {"+", "-", ".", "?"}:
        raise ValidationError(f"Annotation line {line_number} has an invalid strand")
    if fields[7] not in {"0", "1", "2", "."}:
        raise ValidationError(f"Annotation line {line_number} has an invalid phase")


def run_cli(main: Callable[[list[str]], int]) -> int:
    """Run main(argv); report expected failures as `quickalign: <message>`."""
    try:
        return main(sys.argv[1:])
    except ValidationError as exc:
        print(f"quickalign: {exc}", file=sys.stderr)
        return 1
    except subprocess.CalledProcessError as exc:
        print(f"quickalign: command failed ({exc.returncode}): {' '.join(map(str, exc.cmd))}", file=sys.stderr)
        return 1
