#!/usr/bin/env python3
"""Synthetic extreme-depth input for tests/extreme.sh (issue #2): a 12,447 bp plasmid (the real case's length) and
PAIRS pairs of 2x150 Illumina reads with fragment length N(350, 50) and 0.5% substitutions. Writes plasmid.fasta,
reads_R1.fastq.gz, reads_R2.fastq.gz and reads.csv into OUTDIR. Standard library only; deterministic per seed."""
import argparse
import gzip
import random
from pathlib import Path

LENGTH = 12_447
READ = 150
COMPLEMENT = str.maketrans("ACGT", "TGCA")
SUBSTITUTE = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--pairs", type=int, default=4_000_000)
    parser.add_argument("--seed", type=int, default=20260925)
    parser.add_argument("--insert-mean", type=int, default=350)
    parser.add_argument("--insert-sd", type=int, default=50)
    parser.add_argument("--both-orientations", action="store_true")
    args = parser.parse_args()
    rng = random.Random(args.seed)
    ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "plasmid.fasta").write_text(
        ">plasmid\n" + "\n".join(ref[i:i + 60] for i in range(0, LENGTH, 60)) + "\n")
    # A pool of substitution patterns keeps the per-read cost low enough for millions of reads.
    patterns = [sorted(i for i in range(READ) if rng.random() < 0.005) for _ in range(4096)]
    quality = "F" * READ

    def mutate(seq: str) -> str:
        subs = patterns[rng.randrange(len(patterns))]
        if not subs:
            return seq
        chars = list(seq)
        for i in subs:
            chars[i] = SUBSTITUTE[chars[i]][i % 3]
        return "".join(chars)

    with gzip.open(args.outdir / "reads_R1.fastq.gz", "wt", compresslevel=1) as r1, \
            gzip.open(args.outdir / "reads_R2.fastq.gz", "wt", compresslevel=1) as r2:
        for n in range(args.pairs):
            fragment = max(READ + 20, min(600, int(rng.gauss(args.insert_mean, args.insert_sd))))
            start = rng.randrange(0, LENGTH - fragment + 1)
            forward = mutate(ref[start:start + READ])
            reverse = mutate(ref[start + fragment - READ:start + fragment].translate(COMPLEMENT)[::-1])
            if args.both_orientations and n % 2:
                forward, reverse = reverse, forward
            r1.write(f"@x{n}/1\n{forward}\n+\n{quality}\n")
            r2.write(f"@x{n}/2\n{reverse}\n+\n{quality}\n")
    (args.outdir / "reads.csv").write_text(
        "label,technology,layout,read1,read2\nPlasmid reads,illumina,paired,reads_R1.fastq.gz,reads_R2.fastq.gz\n")
    print(f"make_extreme: {args.pairs} pairs on a {LENGTH} bp plasmid in {args.outdir}")


if __name__ == "__main__":
    main()
