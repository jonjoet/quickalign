#!/usr/bin/env python3
"""Check ALIGN_READS intermediates: BAM headers, read groups, counts, no host paths."""
import json
import sys
from pathlib import Path

from fixture_expectations import LABELS, PLATFORMS, READ_REPORTS, REF_TRACKS, REPO, ZERO_MAPPED, bam_header


def mapped_count(flagstat: Path) -> int:
    for line in flagstat.read_text().splitlines():
        count, _, rest = line.partition(" + ")
        if rest.split(" ", 1)[1].startswith("mapped ("):
            return int(count) + int(rest.split(" ", 1)[0])
    raise AssertionError(f"no mapped line in {flagstat}")


def main(outdir):
    out = Path(outdir)
    run = out.parent
    for ref, tracks in REF_TRACKS.items():
        root = out / "intermediates" / "alignments" / ref
        bams = sorted(p.name[: -len(".bam")] for p in root.glob("*.bam"))
        assert bams == sorted(tracks), f"{ref}: only assigned read groups may be aligned: {bams}"
        for tid in tracks:
            bam = root / f"{tid}.bam"
            assert bam.is_file() and (root / f"{tid}.bam.bai").is_file(), bam
            header = bam_header(bam)
            lines = header.splitlines()
            hd = next(line for line in lines if line.startswith("@HD"))
            assert "SO:coordinate" in hd.split("\t"), (ref, tid, hd)
            rg = [line for line in lines if line.startswith("@RG")]
            assert rg == [f"@RG\tID:{tid}\tSM:{LABELS[tid]}\tPL:{PLATFORMS[tid]}"], (ref, tid, rg)
            for leak in (str(REPO), str(run), "/home/"):
                assert leak not in header, (ref, tid, leak)
            mapped = mapped_count(root / f"{tid}.flagstat.txt")
            assert (mapped == 0) == (tid in ZERO_MAPPED[ref]), (ref, tid, mapped)
    checks = out / "intermediates" / "read_checks"
    for tid, expected in READ_REPORTS.items():
        assert json.loads((checks / f"{tid}.reads.json").read_text()) == expected, tid
    print("check_alignments: OK")


if __name__ == "__main__":
    main(sys.argv[1])
