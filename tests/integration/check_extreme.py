#!/usr/bin/env python3
"""tests/extreme.sh: the synthetic plasmid's bundle validates and its full track is over the ceiling. Sampled
(default): the 1M display level is built at about 1M records per window, under the ceiling, as the default
alignment track. With --skip_display_tracks true: the level is skipped, no display BAM exists, no sampling task
ran, and the default view opens no alignment track, while the full BAM and coverage are still there."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from qa_bundle import OVERLAY_TRACK_ID, validate_bundle  # noqa: E402

BIGWIG_MAGIC = bytes.fromhex("26fc8f88")  # 0x888FFC26, little-endian


def main(results: str, pairs: str, skip: str = "false") -> None:
    records = 2 * int(pairs)
    assert records > 2_500_000, "tests/extreme.sh needs EXTREME_PAIRS > 1,250,000 to exceed the default ceiling"
    skipped = {"true": True, "false": False}[skip]
    bundle = Path(results) / "jbrowse" / "plasmid.jbrowse"
    manifest = validate_bundle(bundle)
    assert manifest["display_policy"]["skip_display_tracks"] is skipped, manifest["display_policy"]
    (group,) = manifest["read_groups"]
    track = group["track_id"]
    assert group["preset"] == "minimap2 sr -B4", group["preset"]
    assert group["counts"]["total"] >= records, group["counts"]
    full = group["full"]
    assert full["over_ceiling"] and full["densest_window"]["count"] >= 0.99 * records, full
    (level,) = group["display_levels"]
    assert level["tag"] == "1M", level
    assert (bundle / "alignments" / f"{track}.bam").stat().st_size > 0
    assert (bundle / group["coverage"]["unstranded"]["file"]).read_bytes()[:4] == BIGWIG_MAGIC
    visible = json.loads((bundle / "config.json").read_text())["defaultSession"]["views"][0]["init"]["tracks"]

    with next((Path(results) / "pipeline_info").glob("execution_trace_*.txt")).open(newline="") as handle:
        ran = Counter(row["name"].split(" (")[0].rsplit(":", 1)[-1] for row in csv.DictReader(handle, delimiter="\t"))
    assert (ran["WINDOW_COUNTS"], ran["MOSDEPTH"], ran["UCSC_BEDGRAPHTOBIGWIG"]) == (1, 1, 1), ran
    if skipped:
        assert level == {"target": 1_000_000, "tag": "1M", "status": "skipped"}, level
        assert (ran["DISPLAY_SKIPPED"], ran["SAMTOOLS_DISPLAY"], ran["DISPLAY_LEVEL"]) == (1, 0, 0), ran
        assert not (bundle / "alignments" / "display").exists()
        assert group["default_track_id"] is None, group["default_track_id"]
        assert visible == ["assembly-ReferenceSequenceTrack", OVERLAY_TRACK_ID], visible
        print(f"check_extreme: OK (densest {full['densest_window']['count']} records; display skipped, "
              f"default view without an alignment track)")
        return
    assert (ran["DISPLAY_SKIPPED"], ran["SAMTOOLS_DISPLAY"], ran["DISPLAY_LEVEL"]) == (0, 1, 1), ran
    assert level["status"] == "built", level
    count = level["densest_window"]["count"]
    assert 950_000 <= count <= 1_050_000 and count <= manifest["display_policy"]["ceiling"], level
    assert group["default_track_id"] == f"{track}:display-1M", group["default_track_id"]
    assert visible[-1] == group["default_track_id"], visible
    print(f"check_extreme: OK (densest {full['densest_window']['count']} records; display {count}, "
          f"p={level['probability']:.4f})")


if __name__ == "__main__":
    main(*sys.argv[1:])
