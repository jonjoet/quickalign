"""Report scan gate decisions from actual child timings and retained-count audit."""
import csv
import statistics
import sys
from pathlib import Path

ALLOCATION = 6 * 1024**3


def scan_summary(root, track):
    timing = list(csv.DictReader((root / track / "timing.tsv").open(), delimiter="\t"))
    ratios, increments = [], []
    for round_id in ("1", "2", "3"):
        round_rows = [r for r in timing if r["round"] == round_id]
        baseline, = [float(r["seconds"]) for r in round_rows if r["scenario"] == "baseline"]
        five = [float(r["seconds"]) for r in round_rows if r["scenario"] == "serial"]
        assert len(five) == 5
        ratios.append(sum(five) / baseline)
        increments.append(sum(five[1:]))
    ratio = statistics.median(ratios)
    peak = max(int(r["peak_kib"]) * 1024 for r in timing)
    peak_u = max(int(r["peak_kib"]) * 1024 for r in timing if r["pass"] == track)
    max_retained = int((root / track / "audit.txt").read_text().splitlines()[-1].split()[-1])
    print(f"{track}: median five-pass/U wall ratio {ratio:.3f}x; median incremental scan seconds "
          f"{statistics.median(increments):.2f}; absolute peak RSS {peak} bytes (U {peak_u}, {peak / peak_u:.3f}x); "
          f"effective task memory {ALLOCATION} bytes")
    print((root / track / "audit.txt").read_text(), end="")
    if ratio > 5.5 or peak >= 0.8 * ALLOCATION:
        raise SystemExit(f"ESCALATE: {track} scan wall or absolute RSS gate")
    return peak, max_retained


def calibration(root):
    if not (root / "calibration.tsv").exists():
        return 0, 0
    observed = {}
    for row in csv.DictReader((root / "calibration.tsv").open(), delimiter="\t"):
        key = (row["scenario"], int(row["round"]))
        observed[key] = max(int(row["peak_kib"]) * 1024, observed.get(key, 0))
    base = max(peak for (kind, _), peak in observed.items() if kind == "control")
    counts = sorted(n for kind, n in observed if kind == "stress")
    low, high = counts
    extra = {n: max(0, observed["stress", n] - observed["control", n]) for n in counts}
    slope = max(extra[low] / low, extra[high] / high, (extra[high] - extra[low]) / (high - low))
    print(f"memory calibration: baseline {base} bytes, extra bytes {extra}, conservative slope {slope:.2f} bytes/record")
    return base, slope


if __name__ == "__main__":
    root = Path(sys.argv[1])
    panels = {name: scan_summary(root, name) for name in ("default", "short")}
    if any(retained for _, retained in panels.values()) and not (root / "calibration.tsv").exists():
        raise SystemExit(2)
    base, slope = calibration(root)
    for name, (peak, retained) in panels.items():
        projected = max(peak, base + slope * retained)
        print(f"{name}: projected peak RSS {projected:.0f} bytes")
        if projected >= 0.8 * ALLOCATION:
            raise SystemExit(f"ESCALATE: {name} projected RSS gate")
    print("PASS scans and retained-record projection")
