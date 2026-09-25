#!/usr/bin/env python3
"""One TSV row per reference x read group from the bundle builder's counts documents."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from qa_common import ValidationError, run_cli

HEADER = ["reference", "bundle", "track_id", "label", "technology", "layout", "mapped", "total", "mapped_percent"]


def summarize(documents: list[dict]) -> list[list[str]]:
    rows = []
    for doc in sorted(documents, key=lambda d: d["reference_order"]):
        for group in sorted(doc["read_groups"], key=lambda g: g["order"]):
            mapped, total = group["mapped"], group["total"]
            percent = f"{100 * mapped / total:.2f}" if total else "NA"
            rows.append([doc["reference"], doc["bundle"], group["track_id"], group["label"], group["technology"],
                         group["layout"], str(mapped), str(total), percent])
    return rows


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        raise ValidationError("usage: qa_mapping_summary.py OUT.tsv COUNTS.json...")
    documents = [json.loads(Path(p).read_text(encoding="utf-8")) for p in argv[1:]]
    with open(argv[0], "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(summarize(documents))
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
