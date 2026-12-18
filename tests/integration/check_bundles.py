#!/usr/bin/env python3
"""Acceptance checks for tests/pipeline.sh: the multi-reference run (display_targets 1,2) and the single-reference
run (default targets), schema-5 bundles, per-reference tool lists (#1 M1), full-BAM identity, relocation."""
import csv
import hashlib
import json
import shutil
import stat
import subprocess
import sys
import zipfile
from pathlib import Path

from fixture_expectations import ANNOTATED, REF_TRACKS, REPO, TRACKS, ZERO_MAPPED, bam_header

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import OVERLAY_TRACK_ID, validate_bundle  # noqa: E402

BIGWIG_MAGIC = bytes.fromhex("26fc8f88")  # 0x888FFC26, little-endian
# M1: a bundle lists only tools that touched its reference (refC is unannotated, so no jbrowse text index).
# minimap2 aligns every read group by default, so no bundle lists bwa-mem2.
MUST_LIST = {"refA": {"minimap2", "jbrowse", "mosdepth", "ucsc-bedgraphtobigwig"},
             "refB": {"minimap2", "jbrowse", "mosdepth"}, "refC": {"minimap2", "mosdepth"}}
MUST_NOT_LIST = {"refA": {"bwa-mem2"}, "refB": {"bwa-mem2"}, "refC": {"bwa-mem2", "jbrowse"}}
PRESETS = {"illumina": "minimap2 sr -B4", "nanopore": "minimap2 map-ont"}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect(value, key, sink):
    if isinstance(value, dict):
        if key in value:
            sink.append(value[key])
        for item in value.values():
            collect(item, key, sink)
    elif isinstance(value, list):
        for item in value:
            collect(item, key, sink)


def check_bundle(bundle: Path, prefix: str, reference_id: str, tracks: list[str], annotated: bool, zero: set[str],
                 targets: list[int], intermediates: Path | None = None) -> dict:
    manifest = validate_bundle(bundle)
    assert manifest["sample_name"] == prefix and manifest["reference"]["id"] == reference_id
    assert manifest["schema_version"] == 5 and manifest["display_policy"]["targets"] == targets, bundle
    assert manifest["display_policy"]["skip_display_tracks"] is False, bundle
    groups = manifest["read_groups"]
    assert [g["track_id"] for g in groups] == tracks, bundle
    assert all(g["preset"] == PRESETS[g["technology"]] for g in groups), [(g["track_id"], g["preset"]) for g in groups]
    config = json.loads((bundle / "config.json").read_text())
    head = ["annotation"] if annotated else []
    expected = [*head, OVERLAY_TRACK_ID]
    for g in groups:
        expected += [g["track_id"], *(level["track_id"] for level in g["display_levels"] if level["status"] == "built"),
                     f"{g['track_id']}:coverage"]
    assert [t["trackId"] for t in config["tracks"]] == expected, bundle
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == [
        "assembly-ReferenceSequenceTrack", *head, OVERLAY_TRACK_ID, groups[0]["default_track_id"]], bundle
    assert (bundle / "trix").is_dir() == annotated and (bundle / "annotation").is_dir() == annotated
    assert (bundle / "resolve-local.sh").stat().st_mode & stat.S_IXUSR, "resolve-local.sh lost its executable bit"
    assert not any(p.is_symlink() for p in bundle.rglob("*"))
    for g in groups:
        track = g["track_id"]
        densest = g["full"]["densest_window"]["count"]
        assert [level["status"] for level in g["display_levels"]] == [
            "built" if densest > target else "not_needed" for target in targets], (bundle, track)
        assert (g["counts"]["mapped"] == 0) == (track in zero) and (densest == 0) == (track in zero), (bundle, track)
        assert (bundle / g["coverage"]["unstranded"]["file"]).read_bytes()[:4] == BIGWIG_MAGIC, (bundle, track)
        bams = [bundle / "alignments" / f"{track}.bam"] + [
            bundle / level["files"][0] for level in g["display_levels"] if level["status"] == "built"]
        for bam in bams:
            header = bam_header(bam)
            for leak in (str(REPO), str(bundle.parents[2]), "/home/"):
                assert leak not in header, (bam, leak)
        if intermediates is not None:
            source = intermediates / "alignments" / reference_id / f"{track}.bam"
            assert sha256(bundle / "alignments" / f"{track}.bam") == sha256(source), \
                f"{bundle.name}/{track}: the full BAM must be the aligner's output, byte for byte"
    return manifest


def check_zip(bundle: Path) -> None:
    with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
        assert z.testzip() is None
        names = set(z.namelist())
    expected = {f"{bundle.name}/{p.relative_to(bundle).as_posix()}" for p in bundle.rglob("*")
                if p.is_file() and not p.name.endswith(".local.jbrowse")}
    assert names == expected, names ^ expected


def check_relocation(bundle: Path, scratch: Path) -> dict:
    """Review Focus 5: every location, including the overlay's nested BigWig subadapters, resolves after a move."""
    moved = scratch / "moved dir $'\"&" / bundle.name
    shutil.copytree(bundle, moved)
    stdout = subprocess.run(["bash", str(moved / "resolve-local.sh")], check=True,
                            capture_output=True, text=True).stdout
    local = json.loads(Path(stdout.strip().splitlines()[-1]).read_text())
    paths, uris = [], []
    collect(local, "localPath", paths)
    collect(json.loads((bundle / "config.json").read_text()), "uri", uris)
    assert paths and len(paths) == len(uris), (len(paths), len(uris))
    assert all(Path(p).is_file() and Path(p).is_relative_to(moved) for p in paths), paths
    assert [Path(path).relative_to(moved).as_posix() for path in paths] == uris
    return local


def main(run_dir):
    run = Path(run_dir)
    jb = run / "multi" / "jbrowse"
    assert sorted(p.name for p in jb.iterdir()) == sorted(
        f"fixture_{ref}.jbrowse{suffix}" for ref in REF_TRACKS for suffix in ("", ".zip"))
    for ref, tracks in REF_TRACKS.items():
        bundle = jb / f"fixture_{ref}.jbrowse"
        manifest = check_bundle(bundle, f"fixture_{ref}", ref, tracks, ref in ANNOTATED, ZERO_MAPPED[ref], [1, 2],
                                run / "multi" / "intermediates")
        assert manifest["application"]["version"] == manifest["run"]["pipeline_version"] == "0.5.1"
        tools = set(manifest["tool_versions"])
        assert MUST_LIST[ref] <= tools and not (MUST_NOT_LIST[ref] & tools), (ref, sorted(tools))
        # MINIMAP2_ALIGN's mulled image has samtools 1.23.1; every other samtools step is 1.22.1.
        assert manifest["tool_versions"]["samtools"] == "1.22.1, 1.23.1", manifest["tool_versions"]
        if ref == "refC":
            assert manifest["jbrowse"]["cli_version"] == "not used", manifest["jbrowse"]
        check_zip(bundle)
    with (run / "multi" / "summary" / "mapping_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["reference"], r["track_id"]) for r in rows] == [
        (ref, t) for ref, tracks in REF_TRACKS.items() for t in tracks]
    versions = (run / "multi" / "pipeline_info" / "software_versions.yml").read_text()
    for tool in ("minimap2:", "samtools:", "bgzip:", "jbrowse:", "mosdepth:", "ucsc-bedgraphtobigwig:", "Nextflow:"):
        assert tool in versions, tool
    assert "bwa-mem2" not in versions and "BWAMEM2" not in versions, "BWA-MEM2 ran without --illumina_aligner bwa-mem2"

    single = run / "single" / "jbrowse"
    assert sorted(p.name for p in single.iterdir()) == ["refa.jbrowse"]
    manifest = check_bundle(single / "refa.jbrowse", "refa", "refa", TRACKS, True, ZERO_MAPPED["refA"], [1_000_000])
    assert all(g["default_track_id"] == g["track_id"] for g in manifest["read_groups"]), \
        "the fixture's tracks are far below the default 1M target, so the full BAM is the default track"
    check_relocation(single / "refa.jbrowse", run / "relocation")
    check_relocation(jb / "fixture_refC.jbrowse", run / "relocation-unannotated")
    print("check_bundles: OK")


if __name__ == "__main__":
    main(sys.argv[1])
