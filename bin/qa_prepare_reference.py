#!/usr/bin/env python3
"""Validate one reference FASTA + GFF; write assembly.fasta, features.sorted.gff3 and contigs.json."""
from __future__ import annotations

import argparse
import gzip
import json
import shutil
from pathlib import Path

from qa_common import MAX_CONTIG_LENGTH, ValidationError, open_text, run_cli, validate_gff_fields


def _store_contig(contigs: dict[str, int], name: str, length: int) -> None:
    if length == 0:
        raise ValidationError(f"Reference FASTA sequence {name!r} is empty")
    if name in contigs:
        raise ValidationError(f"Reference FASTA has duplicate sequence identifier: {name}")
    if length > MAX_CONTIG_LENGTH:
        raise ValidationError(f"Reference contig {name!r} is longer than the supported {MAX_CONTIG_LENGTH} bases")
    contigs[name] = length


def read_contigs(path: Path) -> dict[str, int]:
    contigs: dict[str, int] = {}
    current: str | None = None
    length = 0
    try:
        with path.open("rt", encoding="utf-8", newline=None) as handle:
            for line_number, line in enumerate(handle, 1):
                line = line.rstrip("\r\n")
                if line.startswith(">"):
                    if current is not None:
                        _store_contig(contigs, current, length)
                    current = line[1:].split(None, 1)[0] if line[1:].strip() else ""
                    if not current:
                        raise ValidationError(f"Reference FASTA has an empty identifier at line {line_number}")
                    if current in contigs:
                        raise ValidationError(f"Reference FASTA has duplicate sequence identifier: {current}")
                    length = 0
                elif not line:
                    continue
                elif current is None:
                    raise ValidationError("Reference FASTA contains sequence before its first header")
                else:
                    length += len(line)
                    if length > MAX_CONTIG_LENGTH:
                        raise ValidationError(
                            f"Reference contig {current!r} is longer than the supported {MAX_CONTIG_LENGTH} bases"
                        )
            if current is not None:
                _store_contig(contigs, current, length)
    except (OSError, UnicodeError) as exc:
        raise ValidationError(f"Could not read reference FASTA: {path.name}: {exc}") from exc
    if not contigs:
        raise ValidationError("Reference FASTA contains no sequences")
    return contigs


def _marks_circular(attributes: str) -> bool:
    return any(pair.strip() == "Is_circular=true" for pair in attributes.split(";"))


def _check_bounds(seqid: str, start: int, end: int, length: int, circular: bool) -> None:
    """GFF3: a feature crossing the origin of an Is_circular landmark ends at its end position + the length."""
    if circular:
        valid = 1 <= start <= length and start <= end and end - start < length
    else:
        valid = 1 <= start <= end <= length
    if not valid:
        raise ValidationError(f"Annotation coordinates {start}-{end} are outside {seqid}")


def normalize_annotation(source: Path, destination: Path, contigs: dict[str, int]) -> None:
    """Write directives followed by stably coordinate-sorted feature rows."""
    directives: list[str] = []
    features: list[tuple[int, int, int, int, str]] = []
    circular: set[str] = set()
    saw_feature = False
    order = {name: index for index, name in enumerate(contigs)}
    try:
        with open_text(source) as handle:
            for input_index, line in enumerate(handle):
                if line.startswith("##FASTA"):
                    break
                if not line.strip():
                    continue
                if line.startswith("#"):
                    if not saw_feature:
                        directives.append(line.rstrip("\r\n"))
                    continue
                saw_feature = True
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 9:
                    raise ValidationError(f"Annotation line {input_index + 1} must have exactly nine columns")
                seqid = fields[0]
                if seqid not in contigs:
                    raise ValidationError(f"Annotation uses unknown reference sequence {seqid!r}")
                try:
                    start, end = int(fields[3]), int(fields[4])
                except ValueError as exc:
                    raise ValidationError(f"Annotation line {input_index + 1} has invalid coordinates") from exc
                validate_gff_fields(fields, input_index + 1)
                if _marks_circular(fields[8]):
                    circular.add(seqid)
                features.append((order[seqid], start, end, input_index, "\t".join(fields)))
    except ValidationError:
        raise
    except (OSError, UnicodeError, EOFError, gzip.BadGzipFile) as exc:
        raise ValidationError(f"Could not normalize annotation {source.name}: {exc}") from exc
    if not features:
        raise ValidationError("Annotation contains no feature rows before ##FASTA")
    # Bounds are checked after the whole file is read: the Is_circular landmark may follow its features.
    names = list(contigs)
    for index, start, end, _, _ in features:
        _check_bounds(names[index], start, end, contigs[names[index]], names[index] in circular)
    features.sort(key=lambda row: row[:4])
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("wt", encoding="utf-8", newline="\n") as output:
        for directive in directives:
            output.write(directive + "\n")
        for *_, line in features:
            output.write(line + "\n")


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--gff", type=Path, help="optional; without it no features.sorted.gff3 is written")
    args = parser.parse_args(argv)
    contigs = read_contigs(args.fasta)
    if args.gff is not None:
        normalize_annotation(args.gff, Path("features.sorted.gff3"), contigs)
    shutil.copyfile(args.fasta, "assembly.fasta")
    Path("contigs.json").write_text(json.dumps([[name, length] for name, length in contigs.items()]) + "\n",
                                    encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
