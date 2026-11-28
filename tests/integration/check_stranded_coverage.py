"""Check selected bundle files, overlay membership, publication and nested localization."""
import json
import sys
from pathlib import Path

from check_bundles import BIGWIG_MAGIC, check_relocation, check_zip
from qa_bundle import OVERLAY_TRACK_ID, REFERENCE_TRACK_ID, STRANDED_OVERLAY_TRACK_ID, validate_bundle

MODES = ("none-off", "forward-off", "forward-add", "reverse-add", "reverse-replace", "reverse-off", "bwa-forward-add")
LAYOUTS = {"rep": "single", "rep.plus": "paired", "interleaved": "interleaved", "ont": "single"}
REF_GROUPS = {"mixed": list(LAYOUTS), "ont-only": ["ont"]}


def check_bundle(run, name, reference, track_ids):
    *_, direction, mode = name.split("-")
    aligner = "bwa-mem2" if name.startswith("bwa-") else "minimap2"
    bundle = run / name / "jbrowse" / f"{reference}.jbrowse"
    manifest = validate_bundle(bundle)
    assert [g["track_id"] for g in manifest["read_groups"]] == track_ids
    assert (manifest["run"]["strandedness"], manifest["run"]["stranded_coverage"],
            manifest["run"]["illumina_aligner"]) == (direction, mode, aligner)
    signed = mode != "off" and reference == "mixed"
    raw = not signed or mode == "add"
    wanted = {}
    if raw:
        wanted["unstranded"] = OVERLAY_TRACK_ID
    if signed:
        wanted["stranded"] = STRANDED_OVERLAY_TRACK_ID
    assert manifest["coverage_overlay_track_ids"] == wanted
    config = json.loads((bundle / "config.json").read_text())
    by_id = {t["trackId"]: t for t in config["tracks"]}
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == [
        REFERENCE_TRACK_ID, OVERLAY_TRACK_ID if raw else STRANDED_OVERLAY_TRACK_ID, track_ids[0]]
    files, names = [], []
    track_order = list(wanted.values())
    for track_id, group in zip(track_ids, manifest["read_groups"], strict=True):
        layout = LAYOUTS[track_id]
        visible_name = f"{track_id} ({layout})"
        expect_strand = signed and track_id != "ont"
        expect_raw = raw or track_id == "ont"
        assert set(group["coverage"]) == ({"unstranded"} if expect_raw else set()) | (
            {"stranded"} if expect_strand else set())
        track_order.append(track_id)
        if expect_raw:
            track_order.append(f"{track_id}:coverage")
        if expect_strand:
            track_order.append(f"{track_id}:coverage-stranded")
            strand_files = [f"coverage/{sign}/{track_id}.bw" for sign in ("plus", "minus")]
            strand_names = [f"{visible_name} +", f"{visible_name} −"]
            track = by_id[f"{track_id}:coverage-stranded"]
            adapters = track["adapter"]["subadapters"]
            assert [a["bigWigLocation"]["uri"] for a in adapters] == strand_files
            assert [a["name"] for a in adapters] == strand_names
            files.extend(strand_files)
            names.extend(strand_names)
        elif signed:
            files.append(f"coverage/{track_id}.bw")
            names.append(f"{visible_name} (unstranded)")
        for path in group["files"]:
            if path.startswith("coverage/"):
                with (bundle / path).open("rb") as handle:
                    assert handle.read(4) == BIGWIG_MAGIC, (name, reference, path)
        if aligner == "minimap2":
            before = run / "none-off" / "jbrowse" / bundle.name
            relative = f"alignments/{track_id}.bam"
            assert (bundle / relative).read_bytes() == (before / relative).read_bytes()
            if expect_raw:
                relative = f"coverage/{track_id}.bw"
                assert (bundle / relative).read_bytes() == (before / relative).read_bytes()
    assert list(by_id) == track_order, (bundle, list(by_id), track_order)
    if signed:
        overlay = by_id[STRANDED_OVERLAY_TRACK_ID]
        assert overlay["type"] == "MultiQuantitativeTrack"
        assert overlay["displays"] == [{"type": "MultiLinearWiggleDisplay",
                                        "displayId": f"{STRANDED_OVERLAY_TRACK_ID}-MultiLinearWiggleDisplay",
                                        "defaultRendering": "multiline", "scaleType": "linear"}]
        adapters = overlay["adapter"]["subadapters"]
        assert [a["bigWigLocation"]["uri"] for a in adapters] == files
        assert [a["name"] for a in adapters] == names and len(set(names)) == len(names)
    check_zip(bundle)
    check_relocation(bundle, run / "relocated" / name)
    print(f"ok {name}/{reference}: manifest, config, bundle, ZIP and relocation")


def main(run):
    for mode in MODES:
        for reference, tracks in REF_GROUPS.items():
            check_bundle(run, mode, reference, tracks)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
