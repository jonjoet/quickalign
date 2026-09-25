#!/usr/bin/env python3
"""Synthetic SAM for tests/sampling.sh: 20,000 paired templates on one 50 kb contig. One in five has a
supplementary record and one in five has two secondary records, so sampling can be checked per record class."""
import random
import sys

LENGTH = 50_000
rng = random.Random(20260925)
ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
out = sys.stdout
out.write(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:syn\tLN:{LENGTH}\n")


def record(name, flag, pos, mate_pos, tlen, length=100):
    seq = ref[pos - 1:pos - 1 + length]
    out.write(f"{name}\t{flag}\tsyn\t{pos}\t60\t{length}M\t=\t{mate_pos}\t{tlen}\t{seq}\t{'F' * length}\n")


for n in range(20_000):
    name = f"t{n}"
    start = rng.randrange(1, LENGTH - 600)
    mate = start + 250
    record(name, 99, start, mate, 350)
    record(name, 147, mate, start, -350)
    if n % 5 == 1:
        record(name, 2048 | 65, rng.randrange(1, LENGTH - 200), mate, 0, 50)
    if n % 5 == 2:
        for _ in range(2):
            record(name, 256 | 67, rng.randrange(1, LENGTH - 200), mate, 0)
