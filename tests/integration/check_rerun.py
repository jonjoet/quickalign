#!/usr/bin/env python3
"""After a -resume re-run that unassigns (Long reads, refA) into the same outdir: nothing stale may
remain, every task whose own inputs did not change must be CACHED, and only refA's bundle is rebuilt."""
import csv
import sys
import zipfile
from collections import Counter
from pathlib import Path

from fixture_expectations import REDUCED_REF_TRACKS, REPO

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402

# Every preparation, check and alignment task of the reduced run, all unchanged by the edit.
CACHED = {"PREPARE_REFERENCE": 3, "SAMTOOLS_FAIDX": 3, "TABIX_BGZIPTABIX": 2, "BWAMEM2_INDEX": 2,
          "CHECK_READS": 4, "BWAMEM2_MEM": 6, "MINIMAP2_ALIGN": 1, "SAMTOOLS_FLAGSTAT": 7,
          "DISPLAY_WINDOWS": 3, "WINDOW_COUNTS": 7, "SAMTOOLS_DISPLAY": 14, "DISPLAY_LEVEL": 14,
          "MOSDEPTH": 7, "UCSC_BEDGRAPHTOBIGWIG": 7}


def main(outdir):
    for ref, kept in REDUCED_REF_TRACKS.items():
        bundle = Path(outdir) / "jbrowse" / f"fixture_{ref}.jbrowse"
        manifest = validate_bundle(bundle)
        assert [g["track_id"] for g in manifest["read_groups"]] == kept, ref
        names = sorted(p.name for p in (bundle / "alignments").iterdir() if p.is_file())
        assert names == sorted(f"{t}{s}" for t in kept for s in (".bam", ".bam.bai", ".flagstat.txt")), names
        with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
            zipped = {name.split("/")[2].split(".")[0] for name in z.namelist()
                      if "/alignments/" in name and "/display/" not in name}
        assert zipped == set(kept), (ref, zipped)

    trace = Path(outdir) / "pipeline_info" / "execution_trace_rerun.txt"
    with trace.open(newline="") as handle:
        rows = [(row["name"].split(" (")[0].rsplit(":", 1)[-1], row["name"], row["status"])
                for row in csv.DictReader(handle, delimiter="\t")]
    cached = Counter(process for process, _, status in rows if process in CACHED and status == "CACHED")
    recomputed = [name for process, name, status in rows if process in CACHED and status != "CACHED"]
    assert not recomputed and cached == Counter(CACHED), (recomputed, cached)
    configs = {name.split(" (")[1].rstrip(")"): status for process, name, status in rows if process == "JBROWSE_CONFIG"}
    assert configs == {"refA": "COMPLETED", "refB": "CACHED", "refC": "CACHED"}, configs
    # M2: each bundle depends only on its own reference, so refB's and refC's bundles and ZIPs are reused.
    for process in ("JBROWSE_BUNDLE", "ZIP_BUNDLE"):
        statuses = {name.split(" (")[1].rstrip(")"): status for proc, name, status in rows if proc == process}
        assert statuses == {"refA": "COMPLETED", "refB": "CACHED", "refC": "CACHED"}, (process, statuses)
    print("check_rerun: OK")


if __name__ == "__main__":
    main(sys.argv[1])
