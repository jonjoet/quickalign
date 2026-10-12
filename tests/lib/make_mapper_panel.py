#!/usr/bin/env python3
"""Raw-alignment truth panel for tests/mapper.sh: exact reads at known positions of the 12,447 bp test plasmid
(the tests/lib/make_extreme.py sequence), concentrated on the first bases of the contig, where the pinned
BWA-MEM2 build misplaces reads. Writes plasmid.fasta, one FASTQ set per layout, reads.csv and truth.json into
OUTDIR. Standard library only; deterministic.

truth.json maps each track ID to {read name: [[mate, strand, pos], ...]} with mate 0 (unpaired), 1 or 2, strand
"+" or "-", and pos the 1-based leftmost reference base. A name can hold several reads: the single-end file
repeats some names on adjacent records, which a mapper must not mistake for a read pair."""
import argparse
import json
import random
from pathlib import Path

LENGTH = 12_447
READ = 150
FRAGMENT = 350
LONG = 3000
SEED = 20260925            # make_extreme.py's default, so the plasmid is the extreme fixture's
COMPLEMENT = str.maketrans("ACGT", "TGCA")
# Left edge (the misplaced starts are 2-11 on this sequence), two interior loci and the right edge.
STARTS = [*range(1, 31), 100, 5000, LENGTH - READ - 4, LENGTH - READ + 1]
PAIR_STARTS = [*range(1, 31), 400, 6000, LENGTH - FRAGMENT + 1]
DUPLICATES = [(5, 6000), (300, 9000), (2, 7000)]
LONG_STARTS = [1, 2500, 6000, LENGTH - LONG + 1]


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def record(name: str, seq: str) -> str:
    return f"@{name}\n{seq}\n+\n{'F' * len(seq)}\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    rng = random.Random(SEED)
    ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    (out / "plasmid.fasta").write_text(
        ">plasmid\n" + "\n".join(ref[i:i + 60] for i in range(0, LENGTH, 60)) + "\n")

    def read(start: int, length: int = READ) -> str:
        return ref[start - 1:start - 1 + length]

    truth: dict[str, dict[str, list]] = {"single": {}, "paired": {}, "interleaved": {}, "ont": {}}

    single = []
    for start in STARTS:
        single += [record(f"f{start}", read(start)), record(f"r{start}", reverse_complement(read(start)))]
        truth["single"][f"f{start}"] = [[0, "+", start]]
        truth["single"][f"r{start}"] = [[0, "-", start]]
    for number, (first, second) in enumerate(DUPLICATES):
        single += [record(f"dup{number}", read(first)), record(f"dup{number}", read(second))]
        truth["single"][f"dup{number}"] = [[0, "+", first], [0, "+", second]]
    (out / "single.fastq").write_text("".join(single))

    # Each fragment twice: read 1 forward at the fragment's left end, then read 1 reverse at its right end,
    # so both mates are tested at the contig's first bases.
    read1, read2 = [], []
    for start in PAIR_STARTS:
        left, right = read(start), reverse_complement(read(start + FRAGMENT - READ))
        for name, first, second, strands in ((f"a{start}", left, right, "+-"), (f"b{start}", right, left, "-+")):
            read1.append(record(f"{name}/1", first))
            read2.append(record(f"{name}/2", second))
            positions = {"+": start, "-": start + FRAGMENT - READ}
            pair = [[1, strands[0], positions[strands[0]]], [2, strands[1], positions[strands[1]]]]
            truth["paired"][name] = pair
            truth["interleaved"][name] = pair
    (out / "paired_R1.fastq").write_text("".join(read1))
    (out / "paired_R2.fastq").write_text("".join(read2))
    (out / "interleaved.fastq").write_text("".join(a + b for a, b in zip(read1, read2)))

    long_reads = []
    for start in LONG_STARTS:
        long_reads += [record(f"lf{start}", read(start, LONG)),
                       record(f"lr{start}", reverse_complement(read(start, LONG)))]
        truth["ont"][f"lf{start}"] = [[0, "+", start]]
        truth["ont"][f"lr{start}"] = [[0, "-", start]]
    (out / "ont.fastq").write_text("".join(long_reads))

    (out / "reads.csv").write_text(
        "label,technology,layout,read1,read2\n"
        "single,illumina,single,single.fastq,\n"
        "paired,illumina,paired,paired_R1.fastq,paired_R2.fastq\n"
        "interleaved,illumina,interleaved,interleaved.fastq,\n"
        "ont,nanopore,single,ont.fastq,\n")
    (out / "truth.json").write_text(json.dumps(truth, indent=1, sort_keys=True) + "\n")
    counts = {track: sum(len(reads) for reads in names.values()) for track, names in truth.items()}
    print(f"make_mapper_panel: {counts} reads on a {LENGTH} bp plasmid in {out}")


if __name__ == "__main__":
    main()
