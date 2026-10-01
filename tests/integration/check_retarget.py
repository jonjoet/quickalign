#!/usr/bin/env python3
"""After a -resume that changes only --display_targets (1,2 -> 1): every preparation, alignment, density scan,
coverage and target-1 display task is CACHED, every bundle is rebuilt with the new policy, and no target-2 file
remains anywhere in the bundles or ZIPs."""
import csv
import sys
import zipfile
from collections import Counter
from pathlib import Path

from fixture_expectations import REDUCED_REF_TRACKS, REPO

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402

CACHED = {"PREPARE_REFERENCE": 3, "SAMTOOLS_FAIDX": 3, "TABIX_BGZIPTABIX": 2, "BWAMEM2_INDEX": 2, "DISPLAY_WINDOWS": 3,
          "CHECK_READS": 4, "BWAMEM2_MEM": 6, "MINIMAP2_ALIGN": 1, "SAMTOOLS_FLAGSTAT": 7,
          "WINDOW_COUNTS": 7, "SAMTOOLS_DISPLAY": 7, "DISPLAY_LEVEL": 7, "MOSDEPTH": 7, "UCSC_BEDGRAPHTOBIGWIG": 7}


def main(outdir):
    out = Path(outdir)
    for ref, kept in REDUCED_REF_TRACKS.items():
        bundle = out / "jbrowse" / f"fixture_{ref}.jbrowse"
        manifest = validate_bundle(bundle)
        assert manifest["display_policy"]["targets"] == [1], (ref, manifest["display_policy"])
        assert [g["track_id"] for g in manifest["read_groups"]] == kept, ref
        stale = [p.name for p in bundle.rglob("*.2.bam*")]
        assert not stale, (ref, stale)
        with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
            assert not [name for name in z.namelist() if ".2.bam" in name], ref
    trace = out / "pipeline_info" / "execution_trace_retarget.txt"
    with trace.open(newline="") as handle:
        rows = [(row["name"].split(" (")[0].rsplit(":", 1)[-1], row["name"], row["status"])
                for row in csv.DictReader(handle, delimiter="\t")]
    cached = Counter(process for process, _, status in rows if process in CACHED and status == "CACHED")
    recomputed = [name for process, name, status in rows if process in CACHED and status != "CACHED"]
    assert not recomputed and cached == Counter(CACHED), (recomputed, cached)
    for process in ("JBROWSE_CONFIG", "JBROWSE_BUNDLE", "ZIP_BUNDLE"):
        statuses = {name.split(" (")[1].rstrip(")"): status for proc, name, status in rows if proc == process}
        assert statuses == {"refA": "COMPLETED", "refB": "COMPLETED", "refC": "COMPLETED"}, (process, statuses)
    print("check_retarget: OK")


if __name__ == "__main__":
    main(sys.argv[1])
