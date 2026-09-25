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

MAX_CONTIG_LENGTH = 1 << 29
SAFE_TOKEN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
# The bundle's built-in annotation track (qa_bundle.ANNOTATION_TRACK_ID). quickalign 0.1.0 did not
# reserve it, so a label such as "Annotation" produced a duplicate trackId that its own validator rejects.
RESERVED_TRACK_IDS = frozenset({"annotation"})


class ValidationError(Exception):
    """Invalid input; reported as one line on stderr with exit status 1."""


def safe_id(value: str, *, default: str = "track") -> str:
    """Stable identifier for read groups and filenames (quickalign 0.1.0 rule)."""
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "-", value.strip()).strip("-._").lower()
    return cleaned or default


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
