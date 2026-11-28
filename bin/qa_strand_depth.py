#!/usr/bin/env python3
"""Merge a pinned mosdepth total and its strand components at run boundaries."""
from __future__ import annotations

import argparse
import gzip
import json
import zlib
from pathlib import Path

from qa_common import ValidationError, gzip_writer, run_cli

BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
METHODS_PATH = Path(__file__).with_name("qa_strand_methods.json")


def read_contigs(fai: Path) -> dict[bytes, int]:
    contigs = {}
    for number, line in enumerate(fai.read_bytes().splitlines(), 1):
        try:
            name, length, *_ = line.split(b"\t")
            length = int(length)
            if not name or name in contigs or length <= 0:
                raise ValueError
        except ValueError as exc:
            raise ValidationError(f"FAI line {number}: invalid or duplicate contig") from exc
        contigs[name] = length
    if not contigs:
        raise ValidationError("FAI contains no contigs")
    return contigs


def tiles(path: Path, label: str, contigs: dict[bytes, int], order: dict[bytes, int]):
    """Yield (end, depth) runs for every contig, filling only wholly absent contigs."""
    names = list(contigs)
    index = 0
    end = 0
    context = str(path)
    try:
        with path.open("rb") as raw:
            if raw.seek(0, 2) < len(BGZF_EOF):
                raise ValidationError(f"{label} {context}: missing BGZF EOF marker")
            raw.seek(-len(BGZF_EOF), 2)
            if raw.read() != BGZF_EOF:
                raise ValidationError(f"{label} {context}: missing BGZF EOF marker")
            raw.seek(0)
            with gzip.GzipFile(fileobj=raw) as stream:
                for row in stream:
                    fields = row.split(b"\t")
                    context = row
                    try:
                        name, start, stop, depth = fields
                        target = order[name]
                        start, stop, depth = int(start), int(stop), int(depth)
                    except (KeyError, ValueError) as exc:
                        raise ValidationError(f"{label} {context[:120]!r}: invalid depth row or unknown contig") from exc
                    if target < index:
                        raise ValidationError(f"{label} {context[:120]!r}: contig out of FAI order or already complete")
                    if target > index and end:
                        raise ValidationError(f"{label} {names[index].decode()}:{end}: incomplete contig tiling")
                    while index < target:
                        yield contigs[names[index]], 0
                        index += 1
                    if start != end or not start < stop <= contigs[name] or depth < 0:
                        raise ValidationError(f"{label} {context[:120]!r}: expected a nonnegative depth interval starting at {end}")
                    yield stop, depth
                    end = stop
                    if end == contigs[name]:
                        index += 1
                        end = 0
            if end:
                raise ValidationError(f"{label} {names[index].decode()}:{end}: incomplete contig at EOF")
            while index < len(names):
                yield contigs[names[index]], 0
                index += 1
    except (OSError, EOFError, zlib.error) as exc:
        raise ValidationError(f"{label} {context}: cannot read BGZF ({exc})") from exc


def merge(track: str, method: str, library: str, fai: Path, paths: dict[str, Path],
          plus: Path, minus: Path) -> None:
    recipes = json.loads(METHODS_PATH.read_text())
    if method not in ("mosdepth-subtraction-v1", "mosdepth-orientation-v1") or method not in recipes:
        raise ValidationError(f"{track}: unknown strand method {method!r}")
    if library not in ("forward", "reverse"):
        raise ValidationError(f"{track}: unknown library direction {library!r}")
    paired = method == "mosdepth-subtraction-v1"
    reverse_role = "R" if paired else "V"
    formula = "R = X2 - Y2 + A - B; F = U - R" if paired else "F + V = U"
    recipe = recipes[method]
    if (recipe.get("formula"), recipe.get("library"), recipe.get("minus_sign")) != (
        formula, {"forward": ["F", reverse_role], "reverse": [reverse_role, "F"]}, -1,
    ):
        raise ValidationError(f"{track}: strand method {method} contradicts the implemented formula or sign convention")
    roles = ["u", *(item["name"] for item in recipe["passes"])]
    operands = ("x2", "y2", "a", "b") if paired else ("f", "v")
    expected_roles = {"u", *operands}
    if len(roles) != len(expected_roles) or set(roles) != expected_roles or paths.keys() != expected_roles:
        raise ValidationError(f"{track}: expected strand streams {', '.join(('u', *operands))}")
    # Resolve each operand once, outside the run-boundary loop.
    u = roles.index("u")
    if paired:
        x2, y2, a, b = map(roles.index, operands)
    else:
        forward, backward = map(roles.index, operands)
    contigs = read_contigs(fai)
    order = {name: i for i, name in enumerate(contigs)}
    streams = [tiles(paths[role], f"{track} {role.upper()}", contigs, order) for role in roles]
    reverse = library == "reverse"

    try:
        with gzip_writer(plus, compresslevel=6) as positive, gzip_writer(minus, compresslevel=6) as negative:
            for name, length in contigs.items():
                prefix = name + b"\t"
                runs = [next(stream) for stream in streams]
                left = plus_start = minus_start = 0
                last_plus = last_minus = None
                while left < length:
                    right = min(run[0] for run in runs)
                    total = runs[u][1]
                    if paired:
                        r = runs[x2][1] - runs[y2][1] + runs[a][1] - runs[b][1]
                        if not 0 <= r <= total:
                            raise ValidationError(
                                f"{track} U/X2/Y2/A/B {name.decode()}:{left}-{right}: R={r} outside [0, U={total}]"
                            )
                        f = total - r
                    else:
                        f, r = runs[forward][1], runs[backward][1]
                        if f + r != total:
                            raise ValidationError(
                                f"{track} U/F/V {name.decode()}:{left}-{right}: F+V={f + r} differs from U={total}"
                            )
                    p, n = (r, -f) if reverse else (f, -r)
                    if p != last_plus:
                        if last_plus is not None:
                            positive.write(prefix + b"%d\t%d\t%d\n" % (plus_start, left, last_plus))
                        plus_start, last_plus = left, p
                    if n != last_minus:
                        if last_minus is not None:
                            negative.write(prefix + b"%d\t%d\t%d\n" % (minus_start, left, last_minus))
                        minus_start, last_minus = left, n
                    left = right
                    if left < length:
                        for i, (end, _) in enumerate(runs):
                            if end == left:
                                runs[i] = next(streams[i])
                positive.write(prefix + b"%d\t%d\t%d\n" % (plus_start, length, last_plus))
                negative.write(prefix + b"%d\t%d\t%d\n" % (minus_start, length, last_minus))
            for role, stream in zip(roles, streams, strict=True):
                if next(stream, None) is not None:
                    raise ValidationError(f"{track} {role.upper()}: interval after final contig")
    except (OSError, ValidationError):
        plus.unlink(missing_ok=True)
        minus.unlink(missing_ok=True)
        raise
    finally:
        for stream in streams:
            stream.close()


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--track", required=True)
    parser.add_argument("--method", required=True)
    parser.add_argument("--library", required=True)
    parser.add_argument("--fai", type=Path, required=True)
    parser.add_argument("--total", type=Path, required=True)
    parser.add_argument("--pass-dir", type=Path, required=True)
    args = parser.parse_args(argv)
    paths = {"u": args.total}
    for path in args.pass_dir.glob("*.per-base.bed.gz"):
        role = path.name.removesuffix(".per-base.bed.gz")
        if role in paths:
            raise ValidationError(f"{args.track}: duplicate strand stream {role!r}")
        paths[role] = path
    merge(args.track, args.method, args.library, args.fai, paths,
          Path("plus.bedgraph.gz"), Path("minus.bedgraph.gz"))
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
