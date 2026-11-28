"""Generate the mapped ends and unmappable mates of four half-mapped pairs."""
import gzip
import sys
from pathlib import Path

from make_mapper_panel import record, reverse_complement


source, dest = map(Path, sys.argv[1:])
dest.mkdir()
(dest / "plasmid.fasta").write_bytes(source.read_bytes())
reference = "".join(source.read_text().splitlines()[1:])
absent = "N" * 100
pairs = [
    ("r2fwd_only", absent, reference[1000:1100]),
    ("r2rev_only", absent, reverse_complement(reference[2000:2100])),
    ("r1fwd_only", reference[3000:3100], absent),
    ("r1rev_only", reverse_complement(reference[4000:4100]), absent),
    ("proper", reference[5000:5100], reverse_complement(reference[5150:5250])),
]
for mate in (1, 2):
    with gzip.open(dest / f"reads_R{mate}.fastq.gz", "wt") as fastq:
        for pair in pairs:
            fastq.write(record(f"{pair[0]}/{mate}", pair[mate]))
