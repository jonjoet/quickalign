#!/usr/bin/env python3
"""tests/extreme.sh: the synthetic plasmid's bundle validates, its full track is over the ceiling, and the 1M
display level is built at about 1M records per window, under the ceiling, as the default alignment track."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from qa_bundle import validate_bundle  # noqa: E402


def main(bundle: str, pairs: str) -> None:
    records = 2 * int(pairs)
    assert records > 2_500_000, "tests/extreme.sh needs EXTREME_PAIRS > 1,250,000 to exceed the default ceiling"
    manifest = validate_bundle(Path(bundle))
    (group,) = manifest["read_groups"]
    assert group["counts"]["total"] >= records, group["counts"]
    full = group["full"]
    assert full["over_ceiling"] and full["densest_window"]["count"] >= 0.99 * records, full
    (level,) = group["display_levels"]
    assert level["status"] == "built" and level["tag"] == "1M", level
    count = level["densest_window"]["count"]
    assert 950_000 <= count <= 1_050_000 and count <= manifest["display_policy"]["ceiling"], level
    assert group["default_track_id"] == f"{group['track_id']}:display-1M", group["default_track_id"]
    print(f"check_extreme: OK (densest {full['densest_window']['count']} records; display {count}, "
          f"p={level['probability']:.4f})")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
