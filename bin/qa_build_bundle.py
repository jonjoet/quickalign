#!/usr/bin/env python3
"""Assemble one relocatable JBrowse Desktop bundle from staged Nextflow inputs.

No external tools run here: the text index was already built by JBROWSE_TEXT_INDEX.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
from dataclasses import replace
from pathlib import Path, PurePosixPath

from qa_bundle import (
    ANNOTATION_FILES, RESOLVERS, TRIX_FILES, _json_bytes, _localize_config, _write_json, check_inputs,
    config_from_inputs, levels_from_dir, load_contigs, make_manifest, parse_flagstat, products_from_dirs, tracks_from_inputs,
    validate_bundle, write_readmes,
)
from qa_common import ValidationError, run_cli
from qa_versions import merge_versions, tool_versions

REFERENCE_COPIES = ("reference/assembly.fasta", "reference/assembly.fasta.fai")


def _copy(source: Path, destination: Path) -> None:
    if not source.is_file():
        raise ValidationError(f"Staged input is missing: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)  # follows Nextflow's staging symlinks


def build(inputs: dict, staged: Path, outdir: Path) -> dict:
    check_inputs(inputs)
    if outdir.exists():
        raise ValidationError(f"Bundle directory already exists: {outdir}")
    items = inputs["tracks"]
    ids = [item["track_id"] for item in items]
    staged_ids = sorted(path.name[: -len(".bam")] for path in (staged / "alignments").glob("*.bam"))
    if staged_ids != sorted(ids):
        raise ValidationError(f"Staged BAMs {staged_ids} do not match tracks {sorted(ids)}")
    contigs = load_contigs(staged / "contigs.json")
    levels = levels_from_dir(staged / "levels", inputs)
    analyses = products_from_dirs(inputs, contigs, staged / "mixed/caller", staged / "mixed/composition")
    mixed_root = staged / "mixed"
    if mixed_root.exists() and (not mixed_root.is_dir() or any(
            path.name not in ("caller", "composition") for path in mixed_root.iterdir())):
        raise ValidationError("Unexpected staged mixed product roots")
    tracks = tracks_from_inputs(inputs, levels, analyses)
    built = {PurePosixPath(name).name for track in tracks for level in track.built for name in level.files}
    display_dir = staged / "display"
    staged_display = {path.name for path in display_dir.iterdir()} if display_dir.is_dir() else set()
    if staged_display != built:
        raise ValidationError(f"Staged display files {sorted(staged_display)} do not match built levels {sorted(built)}")
    staged_coverage = sorted(path.name for path in (staged / "coverage").glob("*.bw"))
    if staged_coverage != sorted(f"{track_id}.bw" for track_id in ids):
        raise ValidationError(f"Staged coverage {staged_coverage} does not match tracks {sorted(ids)}")
    annotation = inputs["annotation"]
    annotated = annotation is not None
    has_annotation = [(staged / name).is_file() for name in ANNOTATION_FILES]
    if annotated and not all(has_annotation):
        raise ValidationError("Inputs name an annotation but the annotation files are missing from staging")
    if not annotated and any(has_annotation):
        raise ValidationError("Inputs have no annotation but annotation files were staged")
    has_trix = [(staged / name).is_file() for name in TRIX_FILES]
    if annotated and not all(has_trix):
        raise ValidationError("Annotated bundle needs the Trix index staged from JBROWSE_TEXT_INDEX")
    if not annotated and any(has_trix):
        raise ValidationError("Unannotated bundle must not have a Trix index")

    # The staged config came from JBROWSE_CONFIG (+ JBROWSE_TEXT_INDEX). Text-index only adds the
    # aggregate search adapter, so everything else must equal what these inputs produce.
    config = json.loads((staged / "config.json").read_text(encoding="utf-8"))
    search = config.pop("aggregateTextSearchAdapters", None)
    if config != config_from_inputs(inputs, contigs, levels, analyses):
        raise ValidationError("Staged config.json does not match these bundle inputs")
    if (search is not None) != annotated:
        raise ValidationError("config.json must have a text-search adapter exactly when annotated")
    if search is not None:
        config["aggregateTextSearchAdapters"] = search
    version_files = sorted((staged / "versions").glob("*.yml"))
    if not version_files:
        raise ValidationError("No versions.yml files were staged for this bundle")

    outdir.mkdir(parents=True)
    copied = REFERENCE_COPIES + ((*ANNOTATION_FILES, *TRIX_FILES) if annotated else ())
    for relative in copied:
        _copy(staged / relative, outdir / relative)
    final = []
    for track in tracks:
        for name in track.full_files:
            _copy(staged / "alignments" / PurePosixPath(name).name, outdir / name)
        _copy(staged / "coverage" / f"{track.track_id}.bw", outdir / track.coverage_file)
        for level in track.built:
            for name in level.files:
                _copy(staged / "display" / PurePosixPath(name).name, outdir / name)
        if track.mixed is not None:
            for kind in ("caller", "composition"):
                product = track.mixed[kind]
                source = staged / "mixed" / kind / f"{track.track_id}.{kind}"
                for name in ("analysis.json", *(file["path"] for file in product["metadata"]["files"])):
                    _copy(source / name, outdir / product["directory"] / name)
        mapped, total = parse_flagstat((outdir / track.full_files[2]).read_text(encoding="utf-8"))
        final.append(replace(track, mapped=mapped, total=total))
    final_tracks = tuple(final)

    _write_json(outdir / "config.json", config)
    (outdir / "local.template.jbrowse").write_bytes(_json_bytes(_localize_config(config)))
    for name in RESOLVERS:
        shutil.copyfile(staged / "jbrowse_assets" / name, outdir / name)
    os.chmod(outdir / "resolve-local.sh", 0o755)
    write_readmes(outdir, inputs["prefix"], annotated=annotated, tracks=final_tracks)
    versions = tool_versions(merge_versions(path.read_text(encoding="utf-8") for path in version_files))
    _write_json(outdir / "manifest.json", make_manifest(
        outdir, sample_name=inputs["prefix"], reference_id=inputs["reference"]["id"],
        reference_display=inputs["reference"]["display_name"],
        annotation_display=annotation["display_name"] if annotated else None,
        contigs=contigs, tracks=final_tracks, tool_versions=versions, run=inputs["run"],
    ))
    validate_bundle(outdir)
    return {
        "reference": inputs["reference"]["id"],
        "reference_order": inputs["reference"]["order"],
        "bundle": outdir.name,
        "read_groups": [
            {"track_id": t.track_id, "label": t.label, "technology": t.technology, "layout": t.layout,
             "order": item["order"], "mapped": t.mapped, "total": t.total}
            for t, item in zip(final_tracks, items, strict=True)
        ],
    }


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--staged", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--counts", type=Path, required=True)
    args = parser.parse_args(argv)
    inputs = json.loads(args.inputs.read_text(encoding="utf-8"))
    counts = build(inputs, args.staged, args.outdir)
    args.counts.write_text(json.dumps(counts, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
