"""Measure the production merge on 25M (pilot) or 500M (full) tiled input rows."""
import gzip
import hashlib
import itertools
import resource
import shutil
import subprocess
import sys
from pathlib import Path
from time import monotonic

from strand_bgzf import block
from qa_common import BGZF_EOF
from qa_strand_depth import METHODS_PATH

CONTIGS = 20
LENGTH = 155_000_000
# Level at even rows and change at odd rows, independently phased for the five inputs.
STREAMS = {"u": (31, 2), "x2": (12, 2), "y2": (4, 1), "a": (3, 3), "b": (1, 1)}
MEMORY_GATE = 0.8 * 6 * 1024**3


def generate(path, rows, phase, base, amplitude):
    width = LENGTH // rows
    with path.open("wb") as output:
        for c in range(CONTIGS):
            prefix = f"c{c:02d}\t".encode()
            left = 0
            chunk = bytearray()
            for i in range(rows):
                right = (i + 1) * width + phase if i + 1 < rows else LENGTH
                chunk += prefix + b"%d\t%d\t%d\n" % (left, right, base + amplitude * (i % 2))
                left = right
                if len(chunk) >= 60_000:
                    output.write(block(chunk))
                    chunk.clear()
            if chunk:
                output.write(block(chunk))
        output.write(BGZF_EOF)


def expected(rows, step, offsets, initial, changes):
    """Closed-form phase cycle for each sign, independent of the input files."""
    levels = [
        [initial + sum(delta * (parity if i <= phase else 1 - parity)
                       for i, delta in enumerate(changes)) for phase in range(len(offsets))]
        for parity in (0, 1)
    ]
    for contig in range(CONTIGS):
        prefix = f"c{contig:02d}\t".encode()
        left, previous = 0, initial
        for i in range(1, rows):
            for offset, value in zip(offsets, levels[i % 2], strict=True):
                if value != previous:
                    right = i * step + offset
                    yield prefix + b"%d\t%d\t%d\n" % (left, right, previous)
                    left, previous = right, value
        yield prefix + b"%d\t%d\t%d\n" % (left, LENGTH, previous)


def check(path, truth):
    with gzip.open(path, "rb") as result:
        for count, (actual, expect) in enumerate(itertools.zip_longest(result, truth), 1):
            assert actual == expect, (path, count, actual, expect)
    with path.open("rb") as data:
        digest = hashlib.file_digest(data, "sha256").hexdigest()
    return count, path.stat().st_size, digest


def main(mode):
    rows = (5_000_000 if mode == "full" else 250_000)
    aggregate = CONTIGS * rows * len(STREAMS)
    step = LENGTH // rows
    offsets = [phase * (step // 5) for phase in range(5)]
    # Sufficient even if run text compresses poorly and every breakpoint changes both outputs.
    needed = aggregate * 90
    free = shutil.disk_usage(".").free
    print(f"merge {mode}: {aggregate} input rows, {free} available bytes, {needed} required", flush=True)
    if free < needed:
        raise SystemExit(f"ESCALATE: insufficient benchmark disk space ({free} < {needed} bytes)")
    paths = []
    Path("passes").mkdir()
    fai = Path("assembly.fai")
    fai.write_text("".join(f"c{i:02d}\t{LENGTH}\n" for i in range(CONTIGS)))
    for (role, (base, amplitude)), offset in zip(STREAMS.items(), offsets, strict=True):
        path = Path(f"passes/{role}.per-base.bed.gz") if role != "u" else Path("total.per-base.bed.gz")
        generate(path, rows, offset, base, amplitude)
        paths.append(path)
        print(f"input {role}: {CONTIGS * rows} rows, {path.stat().st_size} bytes", flush=True)
    command = [sys.executable, str(METHODS_PATH.with_name("qa_strand_depth.py")),
               "--track", "benchmark", "--method", "mosdepth-subtraction-v1", "--library", "forward",
               "--fai", str(fai), "--total", str(paths[0]), "--pass-dir", "passes"]
    print("command:", " ".join(command), flush=True)
    start = monotonic()
    subprocess.run(command, timeout=3 * 3600, check=True)
    elapsed = monotonic() - start
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024
    speed = aggregate / elapsed
    projection = 500_000_000 / speed
    print(f"elapsed seconds: {elapsed:.3f}; peak RSS bytes: {peak}; allocation bytes: {6 * 1024**3}; "
          f"input rows/s: {speed:.0f}; 500M-row per-track projection seconds: {projection:.1f}; "
          f"dense one-base 15.5B-row projection seconds: {15_500_000_000 / speed:.1f}", flush=True)
    if peak >= MEMORY_GATE or (mode == "full" and elapsed > 7200):
        raise SystemExit("ESCALATE: merge time or memory gate")
    for sign, base, changes in [("plus", 21, (2, -2, 1, -3, 1)), ("minus", -10, (0, -2, 1, -3, 1))]:
        count, size, digest = check(Path(f"{sign}.bedgraph.gz"), expected(rows, step, offsets, base, changes))
        print(f"output {sign}: {count} rows, {size} bytes, sha256 {digest}", flush=True)
    print(f"PASS merge {mode}")


if __name__ == "__main__":
    main(sys.argv[1])
