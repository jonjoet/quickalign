"""Deterministic mixed-reference coverage plateaus with distinct signed depths."""
import csv
import random
import sys
from pathlib import Path

from make_mapper_panel import LENGTH, SEED, record, reverse_complement

root = Path(sys.argv[1])
root.mkdir()
rng = random.Random(SEED)
reference = "".join(rng.choice("ACGT") for _ in range(LENGTH))
(root / "plasmid.fasta").write_text(">plasmid\n" + "\n".join(reference[i:i + 60] for i in range(0, LENGTH, 60)) + "\n")
left = reference[399:549]
right = reverse_complement(reference[599:749])
(root / "single.fastq").write_text(record("ff1", left) + record("ff2", left) + record("rr1", reverse_complement(left)))
for layout, positives, negatives in (("paired", 3, 2), ("interleaved", 4, 3)):
    pairs = [(left, right)] * positives + [(right, left)] * negatives
    records = [(record(f"x{n}/1", r1), record(f"x{n}/2", r2)) for n, (r1, r2) in enumerate(pairs)]
    if layout == "paired":
        for mate in (0, 1):
            (root / f"paired{mate + 1}.fastq").write_text("".join(pair[mate] for pair in records))
    else:
        (root / "interleaved.fastq").write_text("".join(r1 + r2 for r1, r2 in records))
(root / "ont.fastq").write_text(
    record("long", reference[:3000])
    + record("chim", reference[4000:6000] + reverse_complement(reference[8000:10500]))
    + record("junk", "ACGGTCA" * 60)
)
(root / "collisions.csv").write_text(
    "label,technology,layout,read1,read2\n"
    "plus,illumina,single,single.fastq,\n"
    "minus,illumina,single,single.fastq,\n"
)
(root / "long-labels.csv").write_text(
    "label,technology,layout,read1,read2\n"
    "a long single-end Illumina label,illumina,single,single.fastq,\n"
    "ont,nanopore,single,ont.fastq,\n"
)
with (root / "reads.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(("label", "technology", "layout", "read1", "read2", "reference"))
    writer.writerows([
        ("rep", "illumina", "single", "single.fastq", "", "mixed"),
        ("rep.plus", "illumina", "paired", "paired1.fastq", "paired2.fastq", "mixed"),
        ("interleaved", "illumina", "interleaved", "interleaved.fastq", "", "mixed"),
        ("ont", "nanopore", "single", "ont.fastq", "", "mixed"),
        ("ont", "nanopore", "single", "ont.fastq", "", "ont-only"),
    ])
(root / "references.csv").write_text("id,fasta,gff\nmixed,plasmid.fasta,\nont-only,plasmid.fasta,\n")
with (root / "wide-reads.csv").open("w", newline="") as reads, (root / "wide-groups.csv").open("w", newline="") as groups:
    read_writer = csv.writer(reads)
    group_writer = csv.writer(groups)
    read_writer.writerow(("label", "technology", "layout", "read1", "read2"))
    group_writer.writerow(("overlay", "group", "label"))
    for index in range(1, 10):
        label = f"replicate-{index}"
        read_writer.writerow((label, "illumina", "single", "single.fastq", ""))
        group_writer.writerow(("Replicates", "Biological replicates under the same experimental treatment", label))
