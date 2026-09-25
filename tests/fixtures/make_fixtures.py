#!/usr/bin/env python3
"""Deterministic three-reference, four-read-group fixture (standard library only).

refA reproduces jt-dockerfiles quickalign's tests/fixtures/make_fixture.py
sequences exactly (seed 4917) (the quickalign 0.1.0 fixture; the parity gate that
compared bundles was retired in issue #2).
refB = chr1[2500:6000] + random contig: only the nanopore read maps to it.
refC = chr1[0:1800] + random contig, no GFF: short and paired reads map, the
interleaved pair (chr1 2000-2450) does not.
"""
import csv
import gzip
import random
import sys
from pathlib import Path

SINGLE_FILE = "short read's (lane 1).fastq"
PAIRED_LABEL = "Paired 'lane' $1 (O'Brien)"
LONG_LABEL = "Long reads, ONT"
LEGACY_HEADER = ("label", "technology", "layout", "read1", "read2")
HEADER = LEGACY_HEADER + ("reference",)
SHORT = ("Short reads", "illumina", "single", SINGLE_FILE, "")
PAIRED = (PAIRED_LABEL, "illumina", "paired", "mates1/pair.fastq", "mates2/pair.fastq")
INTERLEAVED = ("Interleaved reads", "illumina", "interleaved", "interleaved.fastq.gz", "")
LONG = (LONG_LABEL, "nanopore", "single", "nanopore.fastq", "")
ASSIGNED = [
    SHORT + ("refA",), PAIRED + ("refA",), INTERLEAVED + ("refA",), LONG + ("refA",),
    LONG + ("refB",),
    SHORT + ("refC",), PAIRED + ("refC",), INTERLEAVED + ("refC",),
]
REF_A_GFF = ("##gff-version 3\nchr2\tfixture\tgene\t101\t600\t.\t+\t.\tID=gene2;Name=beta\n"
             "chr1\tfixture\tgene\t101\t900\t.\t+\t.\tID=gene1;Name=alpha\n##FASTA\n>chr1\nACGT\n")
REF_B_GFF = "##gff-version 3\nctgB1\tfixture\tgene\t501\t1000\t.\t-\t.\tID=geneB1;Name=gamma\n"


def _fasta(sequences):
    return "".join(f">{name}\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n"
                   for name, seq in sequences.items())


def _record(name, seq):
    return f"@{name}\n{seq}\n+\n" + "I" * len(seq) + "\n"


def _rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _write_table(path, header, rows, delimiter=","):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter=delimiter, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def make_fixtures(destination):
    root = Path(destination)
    for sub in ("refB", "mates1", "mates2"):
        (root / sub).mkdir(parents=True, exist_ok=True)
    rng = random.Random(4917)
    ref_a = {name: "".join(rng.choices("ACGT", k=length)) for name, length in [("chr1", 12000), ("chr2", 7000)]}
    ref_b = {"ctgB1": ref_a["chr1"][2500:6000], "ctgB2": "".join(random.Random(8123).choices("ACGT", k=3000))}
    ref_c = {"ctgC1": ref_a["chr1"][0:1800], "ctgC2": "".join(random.Random(5531).choices("ACGT", k=1000))}
    (root / "refA.fasta").write_text(_fasta(ref_a))
    (root / "refA.gff3").write_text(REF_A_GFF)
    (root / "refB" / "assembly.fasta").write_text(_fasta(ref_b))
    (root / "refB" / "annotation.gff3.gz").write_bytes(gzip.compress(REF_B_GFF.encode(), mtime=0))
    (root / "refC.fasta").write_text(_fasta(ref_c))
    seq = ref_a["chr1"]
    (root / SINGLE_FILE).write_text(_record("single-map", seq[100:250]) + _record("single-unmapped", "N" * 150))
    (root / "mates1" / "pair.fastq").write_text(_record("pair/1", seq[1000:1150]) + _record("unmapped/1", "N" * 150))
    (root / "mates2" / "pair.fastq").write_text(_record("pair/2", _rc(seq[1300:1450])) + _record("unmapped/2", "N" * 150))
    (root / "interleaved.fastq.gz").write_bytes(gzip.compress(
        (_record("inter/1", seq[2000:2150]) + _record("inter/2", _rc(seq[2300:2450]))).encode(), mtime=0))
    (root / "nanopore.fastq").write_text(_record("ont-map", seq[3000:4500]) + _record("ont-unmapped", "N" * 1500))
    _write_table(root / "read-groups.tsv", LEGACY_HEADER, [SHORT, PAIRED, INTERLEAVED, LONG], delimiter="\t")
    _write_table(root / "reads.csv", HEADER, ASSIGNED)
    _write_table(root / "reads-reduced.csv", HEADER, [row for row in ASSIGNED if row != LONG + ("refA",)])
    (root / "references.csv").write_text(
        "id,fasta,gff\nrefA,refA.fasta,refA.gff3\nrefB,refB/assembly.fasta,refB/annotation.gff3.gz\nrefC,refC.fasta,\n")
    return root


if __name__ == "__main__":
    make_fixtures(sys.argv[1])
