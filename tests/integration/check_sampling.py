#!/usr/bin/env python3
"""tests/sampling.sh: seeded samtools --subsample keeps whole templates (every record class) and nests levels.
Input: DIR holding source.tsv and p<fraction>.tsv files of `QNAME<TAB>FLAG` lines (samtools view | cut -f1,2)."""
import sys
from collections import Counter, defaultdict
from pathlib import Path

FRACTIONS = ("0.10", "0.20", "0.40")


def classes(path: Path) -> dict[str, Counter]:
    by_name: dict[str, Counter] = defaultdict(Counter)
    for line in path.read_text().splitlines():
        name, flag = line.split("\t")
        flag = int(flag)
        kind = "supplementary" if flag & 0x800 else "secondary" if flag & 0x100 else "primary"
        by_name[name][kind] += 1
    return by_name


def main(run_dir: str) -> None:
    run = Path(run_dir)
    source = classes(run / "source.tsv")
    totals = Counter()
    for counts in source.values():
        totals.update(counts)
    assert totals["secondary"] > 0 and totals["supplementary"] > 0, totals
    samples = {f: classes(run / f"p{f}.tsv") for f in FRACTIONS}
    for fraction, sample in samples.items():
        broken = [name for name, counts in sample.items() if counts != source[name]]
        assert not broken, (fraction, len(broken), broken[:5])
        print(f"p={fraction}: {len(sample)} templates, all complete")
    names = [set(samples[f]) for f in FRACTIONS]
    assert names[0] <= names[1] <= names[2], "levels sampled with one seed must be nested"
    print(f"check_sampling: OK (source {dict(totals)})")


if __name__ == "__main__":
    main(sys.argv[1])
