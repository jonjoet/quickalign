#!/usr/bin/env python3
"""The coverage BigWig holds exactly `samtools depth -aa -s` of the full BAM: mosdepth --flag 1796 semantics
(no deletions, overlapping mates counted once). Input: DIR of <stem>.bedgraph (bigWigToBedGraph of the BigWig)
and <stem>.depth (samtools depth -aa -s of the BAM) pairs."""
import sys
from pathlib import Path


def expand(bedgraph: Path) -> dict[tuple[str, int], int]:
    depth = {}
    for line in bedgraph.read_text().splitlines():
        contig, start, end, value = line.split("\t")
        for position in range(int(start) + 1, int(end) + 1):
            depth[(contig, position)] = int(float(value))
    return depth


def main(directory):
    root = Path(directory)
    stems = sorted(path.stem for path in root.glob("*.depth"))
    assert stems, f"no coverage pairs in {root}"
    for stem in stems:
        bigwig = expand(root / f"{stem}.bedgraph")
        mismatches = []
        for line in (root / f"{stem}.depth").read_text().splitlines():
            contig, position, value = line.split("\t")
            if bigwig.get((contig, int(position)), 0) != int(value):
                mismatches.append((contig, position, value, bigwig.get((contig, int(position)), 0)))
        assert not mismatches, (stem, len(mismatches), mismatches[:5])
    print(f"check_coverage: OK ({len(stems)} tracks)")


if __name__ == "__main__":
    main(sys.argv[1])
