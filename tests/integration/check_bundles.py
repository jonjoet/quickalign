#!/usr/bin/env python3
"""Acceptance checks for tests/pipeline.sh: multi-reference and single-reference runs."""
import csv
import json
import shutil
import stat
import subprocess
import sys
import zipfile
from pathlib import Path

from fixture_expectations import ANNOTATED, REF_TRACKS, REPO, TRACKS, ZERO_MAPPED, bam_header

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402

# M1: a bundle lists only tools that touched its reference (refB is Nanopore-only; refC is Illumina-only and unannotated).
MUST_LIST = {"refA": {"bwa-mem2", "minimap2", "jbrowse"}, "refB": {"minimap2", "jbrowse"}, "refC": {"bwa-mem2"}}
MUST_NOT_LIST = {"refA": set(), "refB": {"bwa-mem2"}, "refC": {"minimap2", "jbrowse"}}


def check_bundle(bundle: Path, prefix: str, reference_id: str, tracks: list[str], annotated: bool,
                 zero: set[str]) -> dict:
    manifest = validate_bundle(bundle)
    assert manifest["sample_name"] == prefix and manifest["reference"]["id"] == reference_id
    assert manifest["schema_version"] == (1 if annotated else 2), (bundle, manifest["schema_version"])
    config = json.loads((bundle / "config.json").read_text())
    head = ["annotation"] if annotated else []
    assert [t["trackId"] for t in config["tracks"]] == [*head, *tracks], bundle
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == ["assembly-ReferenceSequenceTrack", *head, tracks[0]]
    assert (bundle / "trix").is_dir() == annotated and (bundle / "annotation").is_dir() == annotated
    assert sorted(p.name[: -len(".bam")] for p in (bundle / "alignments").glob("*.bam")) == sorted(tracks)
    assert (bundle / "resolve-local.sh").stat().st_mode & stat.S_IXUSR, "resolve-local.sh lost its executable bit"
    assert not any(p.is_symlink() for p in bundle.rglob("*"))
    for track in tracks:
        header = bam_header(bundle / "alignments" / f"{track}.bam")
        for leak in (str(REPO), str(bundle.parents[2]), "/home/"):
            assert leak not in header, (bundle, track, leak)
    zero_mapped = {g["track_id"] for g in manifest["read_groups"] if g["counts"]["mapped"] == 0}
    assert zero_mapped == zero, (reference_id, zero_mapped)
    return manifest


def check_zip(bundle: Path) -> None:
    with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as z:
        assert z.testzip() is None
        names = set(z.namelist())
    expected = {f"{bundle.name}/{p.relative_to(bundle).as_posix()}" for p in bundle.rglob("*")
                if p.is_file() and not p.name.endswith(".local.jbrowse")}
    assert names == expected, names ^ expected


def check_relocation(bundle: Path, scratch: Path) -> None:
    moved = scratch / "moved dir $'\"&" / bundle.name
    shutil.copytree(bundle, moved)
    stdout = subprocess.run(["bash", str(moved / "resolve-local.sh")], check=True,
                            capture_output=True, text=True).stdout
    local = json.loads(Path(stdout.strip().splitlines()[-1]).read_text())
    paths = []

    def visit(value):
        if isinstance(value, dict):
            if value.get("locationType") == "LocalPathLocation":
                paths.append(Path(value["localPath"]))
            for item in value.values():
                visit(item)
        elif isinstance(value, list):
            for item in value:
                visit(item)

    visit(local)
    assert paths and all(p.is_file() and p.is_relative_to(moved) for p in paths), paths


def main(run_dir):
    run = Path(run_dir)
    jb = run / "multi" / "jbrowse"
    assert sorted(p.name for p in jb.iterdir()) == sorted(
        f"fixture_{ref}.jbrowse{suffix}" for ref in REF_TRACKS for suffix in ("", ".zip"))
    for ref, tracks in REF_TRACKS.items():
        bundle = jb / f"fixture_{ref}.jbrowse"
        manifest = check_bundle(bundle, f"fixture_{ref}", ref, tracks, ref in ANNOTATED, ZERO_MAPPED[ref])
        tools = set(manifest["tool_versions"])
        assert MUST_LIST[ref] <= tools and not (MUST_NOT_LIST[ref] & tools), (ref, sorted(tools))
        if ref == "refC":
            assert manifest["jbrowse"]["cli_version"] == "not used", manifest["jbrowse"]
            assert manifest["tool_versions"]["samtools"] == "1.22.1", manifest["tool_versions"]
        check_zip(bundle)
    with (run / "multi" / "summary" / "mapping_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["reference"], r["track_id"]) for r in rows] == [
        (ref, t) for ref, tracks in REF_TRACKS.items() for t in tracks]
    versions = (run / "multi" / "pipeline_info" / "software_versions.yml").read_text()
    for tool in ("bwa-mem2:", "minimap2:", "samtools:", "bgzip:", "jbrowse:", "Nextflow:"):
        assert tool in versions, tool

    single = run / "single" / "jbrowse"
    # Single-reference id = safe_id(FASTA stem), lowercased exactly like quickalign 0.1.0's default name.
    assert sorted(p.name for p in single.iterdir()) == ["refa.jbrowse"]
    check_bundle(single / "refa.jbrowse", "refa", "refa", TRACKS, True, ZERO_MAPPED["refA"])
    check_relocation(single / "refa.jbrowse", run / "relocation")
    check_relocation(jb / "fixture_refC.jbrowse", run / "relocation-unannotated")
    print("check_bundles: OK")


if __name__ == "__main__":
    main(sys.argv[1])
