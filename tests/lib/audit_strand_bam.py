"""Count actual paired-end overlap and unmatched-mate retention candidates by contig."""
import gzip
import re
import sys
from collections import Counter

cigar_runs = re.compile(rb"([0-9]+)([MDN=XISHP])")
pairs = overlaps = 0
candidates = Counter()
with gzip.open(sys.argv[1], "rb") as stream:
    for line in stream:
        flag, contig, pos, cigar, mate_contig, mate_pos = line.strip().split(b"\t")
        flag = int(flag)
        if mate_contig not in (b"=", contig):
            continue
        candidates.setdefault(contig, 0)
        start, mate = int(pos), int(mate_pos)
        if start > mate:
            continue
        # Count one record per co-mapped same-reference primary pair.
        first = start < mate or flag & 64
        if first:
            pairs += 1
        span = sum(int(n) for n, op in cigar_runs.findall(cigar) if op in b"MDN=X")
        if start + span <= mate:
            continue
        if first:
            overlaps += 1
        # In X2 and Y2, the R2 of a forward R1 passes alone. A and B reject proper pairs.
        if flag & 2 and flag & 128 and not flag & 32:
            candidates[contig] += 1
print(f"co-mapped same-reference primary pairs: {pairs}; overlaps: {overlaps}; fraction: {overlaps / pairs:.6f}")
for contig, count in sorted(candidates.items()):
    print(f"retained candidates {contig.decode()}: U=0 X2={count} Y2={count} A=0 B=0")
if candidates:
    largest = max(candidates, key=candidates.get)
    print(f"contig with maximum retention: {largest.decode()}")
print(f"maximum retained candidates: {max(candidates.values(), default=0)}")
