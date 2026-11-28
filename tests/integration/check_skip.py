#!/usr/bin/env python3
"""After a -resume that only adds --skip_display_tracks true (into a copy of the sampled `retarget` outdir): no
sampling task runs, one DISPLAY_SKIPPED per track does, alignment, density and coverage tasks are CACHED, every
level is recorded as skipped, no display BAM is left in a bundle or ZIP, and each full BAM and coverage BigWig is
byte-identical to the sampled run's."""
import csv
import hashlib
import json
import sys
import zipfile
from collections import Counter
from pathlib import Path

from fixture_expectations import ANNOTATED, REDUCED_REF_TRACKS, REPO

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import OVERLAY_TRACK_ID, validate_bundle  # noqa: E402

CACHED = {"PREPARE_REFERENCE": 3, "SAMTOOLS_FAIDX": 3, "TABIX_BGZIPTABIX": 2, "DISPLAY_WINDOWS": 3,
          "CHECK_READS": 4, "MINIMAP2_ALIGN": 7, "SAMTOOLS_FLAGSTAT": 7,
          "WINDOW_COUNTS": 7, "MOSDEPTH": 7, "UCSC_BEDGRAPHTOBIGWIG": 7}
TARGET = 1


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(outdir):
    out = Path(outdir)
    sampled = out.parent / "retarget" / "jbrowse"
    defaults = []
    for ref, kept in REDUCED_REF_TRACKS.items():
        bundle = out / "jbrowse" / f"fixture_{ref}.jbrowse"
        manifest = validate_bundle(bundle)
        policy = manifest["display_policy"]
        assert manifest["schema_version"] == 5 and policy["skip_display_tracks"] is True and policy["targets"] == [TARGET]
        assert manifest["run"]["skip_display_tracks"] is True, manifest["run"]
        groups = manifest["read_groups"]
        assert [g["track_id"] for g in groups] == kept, ref
        assert not (bundle / "alignments" / "display").exists(), f"{ref}: stale display files from the sampled run"
        assert not [r["path"] for r in manifest["files"] if "/display/" in r["path"]], ref
        with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
            assert not [name for name in z.namelist() if "/display/" in name], ref
        for g in groups:
            track = g["track_id"]
            assert g["display_levels"] == [{"target": TARGET, "tag": "1", "status": "skipped"}], (ref, track)
            densest = g["full"]["densest_window"]["count"]
            # The full BAM is the default track only where the sampled run would have opened it too.
            assert g["default_track_id"] == (track if densest <= TARGET else None), (ref, track, densest)
            defaults.append(g["default_track_id"])
            for relative in (f"alignments/{track}.bam", f"alignments/{track}.bam.bai", g["coverage"]["unstranded"]["file"]):
                assert sha256(bundle / relative) == sha256(sampled / bundle.name / relative), (ref, relative)
        config = json.loads((bundle / "config.json").read_text())
        head = ["annotation"] if ref in ANNOTATED else []
        assert [t["trackId"] for t in config["tracks"]] == [
            *head, OVERLAY_TRACK_ID, *(i for g in groups for i in (g["track_id"], f"{g['track_id']}:coverage"))], ref
        default = groups[0]["default_track_id"]
        assert config["defaultSession"]["views"][0]["init"]["tracks"] == [
            "assembly-ReferenceSequenceTrack", *head, OVERLAY_TRACK_ID, *([default] if default else [])], ref
        assert "Sampled display tracks were disabled" in (bundle / "README.txt").read_text(), ref
    # Both sides of the rule occur in the fixture. Its first read groups are all at or below the target, so a
    # default view with no alignment track is rendered by `tests/extreme.sh --skip_display_tracks true` instead.
    assert None in defaults and any(defaults), defaults

    with (out / "pipeline_info" / "execution_trace_skip.txt").open(newline="") as handle:
        rows = [(row["name"].split(" (")[0].rsplit(":", 1)[-1], row["name"], row["status"])
                for row in csv.DictReader(handle, delimiter="\t")]
    counts = Counter(process for process, _, _ in rows)
    assert not counts["SAMTOOLS_DISPLAY"] and not counts["DISPLAY_LEVEL"], "a sampling task ran under --skip_display_tracks"
    cached = Counter(process for process, _, status in rows if process in CACHED and status == "CACHED")
    recomputed = [name for process, name, status in rows if process in CACHED and status != "CACHED"]
    assert not recomputed and cached == Counter(CACHED), (recomputed, cached)
    skipped = Counter(status for process, _, status in rows if process == "DISPLAY_SKIPPED")
    assert skipped == Counter(COMPLETED=7), skipped
    for process in ("JBROWSE_CONFIG", "JBROWSE_BUNDLE", "ZIP_BUNDLE"):
        statuses = {name.split(" (")[1].rstrip(")"): status for proc, name, status in rows if proc == process}
        assert statuses == {"refA": "COMPLETED", "refB": "COMPLETED", "refC": "COMPLETED"}, (process, statuses)
    print(f"check_skip: OK ({defaults.count(None)} of {len(defaults)} read groups are too dense to be a default track)")


if __name__ == "__main__":
    main(sys.argv[1])
