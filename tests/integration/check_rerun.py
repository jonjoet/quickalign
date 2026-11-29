#!/usr/bin/env python3
"""After a -resume re-run that unassigns (Long reads, refA) into the same outdir: nothing stale may
remain, every task whose own inputs did not change must be CACHED, and only refA's bundle is rebuilt."""
import csv
import json
import sys
import zipfile
from collections import Counter
from pathlib import Path

from check_bundles import check_relocation, check_zip
from fixture_expectations import REDUCED_REF_TRACKS, REPO

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402

# Every preparation, check and alignment task of the reduced run, all unchanged by the edit.
CACHED = {"PREPARE_REFERENCE": 3, "SAMTOOLS_FAIDX": 3, "TABIX_BGZIPTABIX": 2,
          "CHECK_READS": 4, "MINIMAP2_ALIGN": 7, "SAMTOOLS_FLAGSTAT": 7,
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


SEAM_PREFIX = "QUICKALIGN:DISPLAY_TRACKS:STRAND_DEPTH:"
REFERENCES = {"mixed", "ont-only"}
GROUPS = {"rep", "rep.plus", "interleaved", "ont"}
SIGNED = {"mixed." + track for track in GROUPS - {"ont"}}
TRACKS = SIGNED | {"mixed.ont", "ont-only.ont"}
SCALED_STATES = (
    "forward-off-off", "forward-off-add", "forward-off-replace", "forward-add-off", "forward-add-add",
    "forward-replace-replace", "forward-replace-add", "forward-replace-off", "forward-add-replace",
    "reverse-add-replace",
)


def read_trace(path):
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name, _, tag = row["name"].partition(" (")
            yield name, tag.removesuffix(")"), row["status"], row["hash"]


def check_run_wide_versions(outdir, stranded, scaled):
    path = outdir / "pipeline_info/software_versions.yml"
    collated = path.read_text()
    assert "END_VERSIONS" not in collated, f"{path}: stray END_VERSIONS heredoc delimiter"
    lines = collated.splitlines()
    strand_pass_header = f'"{SEAM_PREFIX}MOSDEPTH_STRAND_PASSES":'
    assert (strand_pass_header in lines) == stranded, (path, strand_pass_header)
    if stranded:
        assert lines[lines.index(strand_pass_header) + 1] == "    mosdepth: 0.3.14", path
    assert ('"QUICKALIGN:DISPLAY_TRACKS:SCALE_COVERAGE":' in lines) == scaled, path


def stranded(run):
    stages = {
        "PREPARE_REFERENCE": REFERENCES, "DISPLAY_WINDOWS": REFERENCES, "SAMTOOLS_FAIDX": REFERENCES,
        "CHECK_READS": GROUPS, "MINIMAP2_ALIGN": TRACKS, "SAMTOOLS_FLAGSTAT": TRACKS,
        "WINDOW_COUNTS": TRACKS, "SAMTOOLS_DISPLAY": {track + ":1M" for track in TRACKS},
        "DISPLAY_LEVEL": {track + ":1M" for track in TRACKS}, "MOSDEPTH": TRACKS,
    }
    for name in ("none-off", "forward-off", "forward-add", "reverse-add", "reverse-replace", "reverse-off"):
        mode = name.split("-")[1]
        expected = dict(stages, UCSC_BEDGRAPHTOBIGWIG=TRACKS - SIGNED if mode == "replace" else TRACKS)
        science = "COMPLETED" if name == "none-off" else "CACHED"
        expected_tasks = {(stage, tag): science for stage, tags in expected.items() for tag in tags}
        if mode != "off":
            for sign in ("plus", "minus"):
                for tag in SIGNED:
                    expected_tasks["UCSC_BEDGRAPHTOBIGWIG", f"{tag}:{sign}"] = (
                        "CACHED" if mode == "replace" else "COMPLETED")
        for stage in ("JBROWSE_CONFIG", "JBROWSE_BUNDLE", "ZIP_BUNDLE"):
            expected_tasks.update({(stage, ref): "COMPLETED" for ref in REFERENCES})
        tasks = {}
        path = run / name / "pipeline_info" / f"execution_trace_{name}.txt"
        for qualified, tag, status, hash_ in read_trace(path):
            if qualified.startswith(SEAM_PREFIX):
                continue
            stage = qualified.rsplit(":", 1)[-1]
            if stage in ("MAPPING_SUMMARY", "DUMP_SOFTWARE_VERSIONS"):
                continue
            assert (stage, tag) not in tasks, (name, stage, tag)
            tasks[stage, tag] = status
            if stage == "JBROWSE_BUNDLE":
                work, = (run / "work").glob(hash_ + "*")
                versions = "".join(file.read_text() for file in (work / "inputs/versions").glob("*.yml"))
                assert (SEAM_PREFIX in versions) == (mode != "off" and tag == "mixed"), (name, tag)
        assert tasks == expected_tasks, (name, tasks.items() - expected_tasks.items(),
                                          expected_tasks.items() - tasks.items())
        check_run_wide_versions(run / name, stranded=mode != "off", scaled=False)
        print(f"ok {name}: task names, tags, cache statuses, and per-reference versions")


def product_dirs(track, strand, scale):
    signed = track in SIGNED and strand != "off"
    raw = (() if signed and strand == "replace" else ("",)) + (("plus", "minus") if signed else ())
    scaled = tuple(f"scaled/{product}" if product else "scaled" for product in raw)
    return (() if scale == "replace" else raw) + (() if scale == "off" else scaled)


def scaled(run):
    upstream = {
        "PREPARE_REFERENCE": REFERENCES, "DISPLAY_WINDOWS": REFERENCES, "SAMTOOLS_FAIDX": REFERENCES,
        "CHECK_READS": GROUPS, "MINIMAP2_ALIGN": TRACKS, "SAMTOOLS_FLAGSTAT": TRACKS,
        "WINDOW_COUNTS": TRACKS, "SAMTOOLS_DISPLAY": {track + ":1M" for track in TRACKS},
        "DISPLAY_LEVEL": {track + ":1M" for track in TRACKS}, "MOSDEPTH": TRACKS,
    }
    converted = set()
    for index, state in enumerate(SCALED_STATES):
        direction, strand, scale = state.split("-")
        name = f"scaled-{state}"
        science = "CACHED" if index else "COMPLETED"
        expected = {(stage, tag): science for stage, tags in upstream.items() for tag in tags}
        versions = {ref: Counter() for ref in REFERENCES}
        for track in TRACKS:
            ref = track.split(".")[0]
            for product in product_dirs(track, strand, scale):
                tag = f"{track}:{product}" if product else track
                # Only the signed streams depend on library direction.
                cache_key = tag, direction if product.endswith(("plus", "minus")) else None
                status = "CACHED" if cache_key in converted else "COMPLETED"
                converted.add(cache_key)
                expected["UCSC_BEDGRAPHTOBIGWIG", tag] = status
                versions[ref]["UCSC_BEDGRAPHTOBIGWIG"] += 1
                if product.startswith("scaled"):
                    expected["SCALE_COVERAGE", tag] = status
                    versions[ref]["SCALE_COVERAGE"] += 1
        for stage in ("JBROWSE_CONFIG", "JBROWSE_BUNDLE", "ZIP_BUNDLE"):
            expected.update({(stage, ref): "COMPLETED" for ref in REFERENCES})
        tasks = {}
        path = run / name / "pipeline_info" / f"execution_trace_{name}.txt"
        for qualified, tag, status, hash_ in read_trace(path):
            if qualified.startswith(SEAM_PREFIX):
                continue
            stage = qualified.rsplit(":", 1)[-1]
            if stage in ("MAPPING_SUMMARY", "DUMP_SOFTWARE_VERSIONS"):
                continue
            assert (stage, tag) not in tasks, (name, stage, tag)
            tasks[stage, tag] = status
            if stage == "JBROWSE_BUNDLE":
                work, = (run / "scaled-cache/work").glob(hash_ + "*")
                fragments = [file.read_text().splitlines()[0]
                             for file in (work / "inputs/versions").glob("*.yml")]
                assert all(header.startswith('"') and header.endswith('":') for header in fragments), (work, fragments)
                stages = Counter(header.rstrip('":').rsplit(":", 1)[-1] for header in fragments)
                for coverage_stage in ("SCALE_COVERAGE", "UCSC_BEDGRAPHTOBIGWIG"):
                    assert stages[coverage_stage] == versions[tag][coverage_stage], (name, tag, stages, versions)
                signed = strand != "off" and tag == "mixed"
                assert stages["MOSDEPTH_STRAND_PASSES"] == len(SIGNED) * signed, (name, tag, stages)
                assert stages["MERGE_STRAND_DEPTH"] == len(SIGNED) * signed, (name, tag, stages)
        assert tasks == expected, (name, tasks.items() - expected.items(), expected.items() - tasks.items())
        check_run_wide_versions(run / name, stranded=strand != "off", scaled=scale != "off")
        print(f"ok {name}: task names, tags, cache statuses, and per-reference versions")


def grouped(run):
    group = "Biological replicates under the same experimental treatment"
    members = {
        "rep": {"track_id": "rep", "group": group, "color": "#458bfe"},
        "rep.plus": {"track_id": "rep.plus", "group": group, "color": "#003482"},
        "interleaved": {"track_id": "interleaved", "group": group, "color": "#236ade"},
        "ont": {"track_id": "ont", "group": "Nanopore", "color": "#959609"},
    }
    alone = {"mixed": [], "ont-only": []}
    initial = {"mixed": [("Replicates", ("rep", "rep.plus")), ("Comparison", ("rep", "ont"))],
               "ont-only": [("Comparison", ("ont",))]}
    edited = {**initial, "mixed": [("Replicates", ("rep", "rep.plus", "interleaved")), initial["mixed"][1]]}
    illumina = {**alone, "mixed": [edited["mixed"][0], ("Comparison", ("rep",))]}
    states = [
        ("group-explicit", alone), ("group-preset", alone), ("group-sheet", initial), ("group-sheet-explicit", initial),
        ("group-edit", edited), ("group-illumina", illumina), ("group-removed", alone),
    ]
    bundle_stages = {"JBROWSE_CONFIG", "JBROWSE_BUNDLE", "ZIP_BUNDLE"}
    excluded = {"MAPPING_SUMMARY", "DUMP_SOFTWARE_VERSIONS"}
    matrix = "scaled-forward-replace-replace"
    expected_tasks = {(name, tag) for name, tag, _, _ in read_trace(
        run / matrix / "pipeline_info" / f"execution_trace_{matrix}.txt"
    ) if name.rsplit(":", 1)[-1] not in excluded}
    hashes = {}
    for name, by_ref in states:
        actual_tasks = set()
        trace = run / name / "pipeline_info" / f"execution_trace_{name}.txt"
        for qualified, tag, status, hash_ in read_trace(trace):
            stage = qualified.rsplit(":", 1)[-1]
            if stage in excluded:
                continue
            task = qualified, tag
            assert task not in actual_tasks, (name, task)
            actual_tasks.add(task)
            cache_key = (*task, tuple(by_ref[tag]) if stage in bundle_stages else ())
            expected = ("CACHED", hashes[cache_key]) if cache_key in hashes else ("COMPLETED", hash_)
            assert (status, hash_) == expected, (name, task, (status, hash_), expected)
            if cache_key not in hashes:
                assert all(key[:2] != task or prior != hash_ for key, prior in hashes.items()), (name, task, hash_)
            hashes[cache_key] = hash_
        assert actual_tasks == expected_tasks, (name, actual_tasks ^ expected_tasks)

        for ref, overlays in by_ref.items():
            bundle = run / name / "jbrowse" / f"{ref}.jbrowse"
            manifest = validate_bundle(bundle)
            assert manifest["grouped_overlays"] == [
                {"name": overlay, "members": [members[tid] for tid in tids]} for overlay, tids in overlays
            ], (name, ref)
            assert "rnaseq" not in manifest["run"], (name, ref)
            assert tuple(manifest["run"][key] for key in ("strandedness", "stranded_coverage", "scaled_coverage")) == (
                "forward", "replace", "replace",
            ), (name, ref)
            config = json.loads((bundle / "config.json").read_text())
            overlay_ids = [f"overlay:group:{overlay}" for overlay, _ in overlays]
            fallback = ["overlay:coverage-stranded-scaled" if ref == "mixed" else "overlay:coverage-scaled"]
            initial_ids = ["assembly-ReferenceSequenceTrack", *(overlay_ids or fallback), "rep" if ref == "mixed" else "ont"]
            assert config["defaultSession"]["views"][0]["init"]["tracks"] == initial_ids, (name, ref)
            assert [track["trackId"] for track in config["tracks"] if track["trackId"].startswith("overlay:group:")] == overlay_ids
            cold = run / "group-explicit" / "jbrowse" / bundle.name
            assert {path.relative_to(bundle): path.read_bytes() for path in (bundle / "coverage").rglob("*.bw")} == {
                path.relative_to(cold): path.read_bytes() for path in (cold / "coverage").rglob("*.bw")
            }, (name, ref)
            check_zip(bundle)
            with zipfile.ZipFile(bundle.with_name(bundle.name + ".zip")) as zipped:
                for relative in ("config.json", "manifest.json", "local.template.jbrowse", "README.txt", "README.html"):
                    assert zipped.read(f"{bundle.name}/{relative}") == (bundle / relative).read_bytes(), (name, ref, relative)
            if name == "group-edit":
                local = check_relocation(bundle, run / "relocated" / name)
                assert local["defaultSession"] == config["defaultSession"]
                for portable, relocated in zip(config["tracks"], local["tracks"], strict=True):
                    assert relocated["trackId"] == portable["trackId"]
                    if portable["trackId"] in overlay_ids:
                        for source, resolved in zip(portable["adapter"]["subadapters"],
                                                    relocated["adapter"]["subadapters"], strict=True):
                            assert (resolved["name"], resolved["group"], resolved["color"]) == (
                                source["name"], source["group"], source["color"],
                            )
        print(f"ok {name}: exact task hashes and statuses, BigWig bytes, default overlays and ZIP contents")


def factors(run):
    bundle_stages = {"JBROWSE_CONFIG", "JBROWSE_BUNDLE", "ZIP_BUNDLE"}
    excluded = {"MAPPING_SUMMARY", "DUMP_SOFTWARE_VERSIONS"}
    matrix = "scaled-forward-replace-add"
    expected_tasks = {(name, tag) for name, tag, _, _ in read_trace(
        run / matrix / "pipeline_info" / f"execution_trace_{matrix}.txt"
    ) if name.rsplit(":", 1)[-1] not in excluded}
    baseline, previous = {}, {}
    for state, changed_tracks, changed_refs in (
        ("none", TRACKS, REFERENCES),
        ("label", TRACKS, REFERENCES),
        ("respelled", set(), set()),
        ("edit", {"mixed.rep"}, {"mixed"}),
        ("reference", {"ont-only.ont"}, {"ont-only"}),
        ("removed", set(), set()),
    ):
        name = f"factor-{state}"
        trace = run / name / "pipeline_info" / f"execution_trace_{name}.txt"
        hashes = {}
        for qualified, tag, status, hash_ in read_trace(trace):
            stage = qualified.rsplit(":", 1)[-1]
            if stage in excluded:
                continue
            task = qualified, tag
            assert task not in hashes, (name, task)
            track, _, product = tag.partition(":")
            changed = (
                state == "none" or stage in bundle_stages and tag in changed_refs
                or stage in ("SCALE_COVERAGE", "UCSC_BEDGRAPHTOBIGWIG") and product.startswith("scaled")
                and track in changed_tracks
            )
            if changed:
                assert status == "COMPLETED" and hash_ != previous.get(task), (name, task, status, hash_)
            else:
                prior = baseline if state == "removed" else previous
                assert (status, hash_) == ("CACHED", prior.get(task)), (name, task, status, hash_, prior.get(task))
            hashes[task] = hash_
        assert hashes.keys() == expected_tasks, (name, hashes.keys() ^ expected_tasks)
        if state == "none":
            baseline = hashes
        previous = hashes
        print(f"ok {name}: exact tasks, cache statuses and hashes")


if __name__ == "__main__":
    if sys.argv[1] == "--stranded":
        stranded(Path(sys.argv[2]))
        scaled(Path(sys.argv[2]))
    elif sys.argv[1] == "--grouped":
        grouped(Path(sys.argv[2]))
    elif sys.argv[1] == "--factors":
        factors(Path(sys.argv[2]))
    else:
        main(sys.argv[1])
