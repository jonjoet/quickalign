#!/usr/bin/env python3
"""tests/window_counts.sh: WINDOW_COUNTS' one-pass counts equal `samtools view -c` for every window.

`make RUN` writes reads.sam (every flag class, placed and unplaced unmapped records, a reference-length-0 CIGAR,
D/N ops, and a CIGAR over 65,535 ops that BAM stores as a kS mN placeholder) and windows.bed. `check RUN` compares
qa_window_counts.py's output on samtools' sorted reads.bam with expected.tsv (samtools view -c -L per window)."""
import random
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "bin"))
from qa_window_counts import window_counts  # noqa: E402
from qa_windows import windows  # noqa: E402

CONTIGS = [("chr1:alt{1}", 234_567), ("b", 30_000), ("c", 100_001)]
FLAGS = [0, 0x1 | 0x2 | 0x40, 0x10, 0x100, 0x800, 0x400, 0x200, 0x1 | 0x8 | 0x80]


def make(run: Path) -> None:
    rng = random.Random(7)
    lines = ["@HD\tVN:1.6\tSO:unsorted"] + [f"@SQ\tSN:{name}\tLN:{length}" for name, length in CONTIGS]
    n = 0

    def add(rname, pos, flag, cigar, seq):
        nonlocal n
        n += 1
        lines.append(f"r{n}\t{flag}\t{rname}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t*")

    for name, length in CONTIGS:
        for _ in range(300):
            span = rng.choice([1, 100, 150, 9_999, 10_000, 25_000])
            pos = rng.randrange(1, max(2, length - span))
            add(name, pos, rng.choice(FLAGS), f"{span}M", "*")
        for pos in (1, 10_000, 10_001, 100_000, 110_001, length - 10_000, length):
            if 1 <= pos <= length:
                add(name, pos, 0x1 | 0x4 | 0x80, "*", "*")             # placed unmapped mate
                add(name, pos, 0, "10S5I", "A" * 15)                    # reference length 0
                add(name, pos, 0, "5M300D5M2000N5M", "*")
    add("chr1:alt{1}", 120_000, 0, "1M1I" * 32_768, "A" * 65_536)      # 65,536 ops: kS mN placeholder in BAM
    for _ in range(5):
        add("*", 0, 0x4, "*", "*")                                      # unplaced unmapped
    (run / "reads.sam").write_text("\n".join(lines) + "\n")
    (run / "windows.bed").write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in windows(CONTIGS)))


def check(run: Path) -> None:
    rows, total = window_counts(run / "reads.bam", run / "windows.bed")
    expected = []
    for line in (run / "expected.tsv").read_text().splitlines():
        contig, start, end, count = line.split("\t")
        expected.append((contig, int(start), int(end), int(count)))
    assert rows == expected, [(a, b) for a, b in zip(rows, expected) if a != b][:5]
    assert total == int((run / "total.txt").read_text()), total
    print(f"check_window_counts: OK ({len(rows)} windows, {total} records)")


if __name__ == "__main__":
    {"make": make, "check": check}[sys.argv[1]](Path(sys.argv[2]))
