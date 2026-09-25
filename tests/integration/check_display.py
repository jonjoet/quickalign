#!/usr/bin/env python3
"""Check DISPLAY_TRACKS intermediates of the capstone (--save_intermediates, display_targets 1,2, ceiling 1000):
windows, densest counts, which levels are built, sampling facts, and the display BAMs."""
import sys
from pathlib import Path

from fixture_expectations import REF_TRACKS, REPO, ZERO_MAPPED, bam_header

sys.path.insert(0, str(REPO / "bin"))
from qa_common import level_tag  # noqa: E402

TARGETS = [1, 2]
CEILING = 1000


def read_level(path: Path) -> dict[str, str]:
    return dict(line.split("\t", 1) for line in path.read_text().splitlines())


def main(outdir):
    out = Path(outdir)
    built = 0
    for ref, tracks in REF_TRACKS.items():
        bed = [line.split("\t") for line in (out / "intermediates" / "references" / ref / f"{ref}.windows.bed").read_text().splitlines()]
        root = out / "intermediates" / "display" / ref
        for track in tracks:
            rows = [line.split("\t") for line in (root / f"{track}.windows.tsv").read_text().splitlines()]
            assert [row[:3] for row in rows] == bed, (ref, track)
            densest = max(int(row[3]) for row in rows)
            assert (densest == 0) == (track in ZERO_MAPPED[ref]), (ref, track, densest)
            bigwig = root / f"{track}.bw"
            assert bigwig.read_bytes()[:4] == bytes.fromhex("26fc8f88"), bigwig  # BigWig magic 0x888FFC26, little-endian
            for target in TARGETS:
                tag = level_tag(target)
                level = read_level(root / f"{track}.{tag}.level.tsv")
                assert int(level["source_count"]) == densest and int(level["target"]) == target, level
                assert (int(level["ceiling"]), int(level["seed"])) == (CEILING, 42), level
                bam = root / "display" / f"{track}.{tag}.bam"
                if densest > target:
                    built += 1
                    assert level["status"] == "built", (ref, track, target, level)
                    assert abs(float(level["probability"]) - target / densest) < 1e-9, level
                    assert int(level["display_count"]) <= CEILING and int(level["display_records"]) >= 0, level
                    assert bam.is_file() and bam.with_name(bam.name + ".bai").is_file(), bam
                    assert f"@RG\tID:{track}" in bam_header(bam), bam
                else:
                    assert level["status"] == "not_needed" and not bam.exists(), (ref, track, target, level)
    assert built > 0, "the capstone must build at least one display level"
    print(f"check_display: OK ({built} display levels built)")


if __name__ == "__main__":
    main(sys.argv[1])
