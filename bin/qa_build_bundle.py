#!/usr/bin/env python3
"""Assemble one relocatable JBrowse Desktop bundle from staged Nextflow inputs.

No external tools run here: the text index was already built by JBROWSE_TEXT_INDEX.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path

from qa_bundle import (
    BundleTrack, _json_bytes, _localize_config, _write_json, check_inputs, config_from_inputs,
    load_contigs, make_manifest, parse_flagstat, validate_bundle, write_readmes,
)
from qa_common import ValidationError, run_cli
from qa_versions import merge_versions, tool_versions

RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
ANNOTATION_FILES = ("annotation/features.gff3.gz", "annotation/features.gff3.gz.tbi")
TRIX_FILES = ("trix/assembly.ix", "trix/assembly.ixx", "trix/assembly_meta.json")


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
    if config != config_from_inputs(inputs, contigs):
        raise ValidationError("Staged config.json does not match these bundle inputs")
    if (search is not None) != annotated:
        raise ValidationError("config.json must have a text-search adapter exactly when annotated")
    if search is not None:
        config["aggregateTextSearchAdapters"] = search

    outdir.mkdir(parents=True)
    copied = ("reference/assembly.fasta", "reference/assembly.fasta.fai")
    if annotated:
        copied += ANNOTATION_FILES + TRIX_FILES
    for relative in copied:
        _copy(staged / relative, outdir / relative)
    tracks = []
    for item in items:
        track_id = item["track_id"]
        for suffix in (".bam", ".bam.bai", ".flagstat.txt"):
            _copy(staged / "alignments" / f"{track_id}{suffix}", outdir / "alignments" / f"{track_id}{suffix}")
        mapped, total = parse_flagstat((outdir / "alignments" / f"{track_id}.flagstat.txt").read_text(encoding="utf-8"))
        names = item["read_names"]
        tracks.append(BundleTrack(track_id, item["label"], item["technology"], item["layout"],
                                  names[0], names[1] if len(names) > 1 else None, mapped, total))
    tracks_tuple = tuple(tracks)

    _write_json(outdir / "config.json", config)  # canonical bytes, as d9cea0f rewrote after text-index
    (outdir / "local.template.jbrowse").write_bytes(_json_bytes(_localize_config(config)))
    for name in RESOLVERS:
        shutil.copyfile(staged / "jbrowse_assets" / name, outdir / name)
    os.chmod(outdir / "resolve-local.sh", 0o755)
    write_readmes(outdir, inputs["prefix"], annotated=annotated)
    version_files = sorted((staged / "versions").glob("*.yml"))
    if not version_files:
        raise ValidationError("No versions.yml files were staged for this bundle")
    versions = tool_versions(merge_versions(path.read_text(encoding="utf-8") for path in version_files))
    _write_json(outdir / "manifest.json", make_manifest(
        outdir, sample_name=inputs["prefix"], reference_id=inputs["reference"]["id"],
        reference_display=inputs["reference"]["display_name"],
        annotation_display=annotation["display_name"] if annotated else None,
        contigs=contigs, tracks=tracks_tuple, tool_versions=versions, run=inputs["run"],
    ))
    validate_bundle(outdir)
    return {
        "reference": inputs["reference"]["id"],
        "reference_order": inputs["reference"]["order"],
        "bundle": outdir.name,
        "read_groups": [
            {"track_id": t.track_id, "label": t.label, "technology": t.technology, "layout": t.layout,
             "order": item["order"], "mapped": t.mapped, "total": t.total}
            for t, item in zip(tracks_tuple, items, strict=True)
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
