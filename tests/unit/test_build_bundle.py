import hashlib
import json
import shutil
import stat
import subprocess
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

import pytest

import qa_build_bundle
import qa_bundle_config
from qa_bundle import (ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID, STRANDED_OVERLAY_TRACK_ID, STRAND_METHODS, config_from_inputs, levels_from_dir, load_levels,
                       make_config, parse_level, tracks_from_manifest, validate_bundle, _json_bytes, _localize_config)
from qa_common import RESERVED_TRACK_IDS, ValidationError, level_tag

BIN = Path(__file__).resolve().parents[2] / "bin"
ASSETS = BIN.parent / "assets" / "jbrowse"
RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
CONTIGS = {"ctg": 4}
TRACKS = [
    {"track_id": "reads-one", "label": "reads one", "technology": "illumina", "layout": "paired",
     "read_names": ["R 1.fastq.gz", "R 2.fastq.gz"], "order": 0, "strand_method": ""},
    {"track_id": "long-reads-ont", "label": "Long reads, ONT", "technology": "nanopore", "layout": "single",
     "read_names": ["ont.fq"], "order": 1, "strand_method": ""},
]
FLAGSTAT = ("4 + 0 in total (QC-passed reads + QC-failed reads)\n0 + 0 primary duplicates\n"
            "2 + 0 primary mapped (66.67% : N/A)\n3 + 0 mapped (75.00% : N/A)\n")
RUN = {"engine": "nextflow", "pipeline_version": "0.5.1", "nextflow_version": "26.04.6",
       "sort_memory_per_worker": "256M", "illumina_aligner": "minimap2", "display_targets": [1000, 5000],
       "display_ceiling": 2_500_000, "display_seed": 42, "skip_display_tracks": False,
       "strandedness": "none", "stranded_coverage": "off", "scaled_coverage": "off"}
INPUTS = {
    "prefix": "sample_refA",
    "reference": {"id": "refA", "display_name": "ref original.fa", "order": 0},
    "annotation": {"display_name": "genes original.gff3"},
    "tracks": TRACKS,
    "grouped_overlays": [],
    "run": RUN,
}
UNANNOTATED = {**INPUTS, "prefix": "sample_refC", "annotation": None}
SKIPPED = {**INPUTS, "run": {**RUN, "skip_display_tracks": True}}
# Densest-window counts: reads-one is above the 1000 target (level 1k built), long-reads-ont below both.
DENSEST = {"reads-one": 3000, "long-reads-ont": 500}
TRIX_ADAPTER = {
    "type": "TrixTextSearchAdapter", "textSearchAdapterId": "assembly-index",
    "ixFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ix"},
    "ixxFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ixx"},
    "metaFilePath": {"locationType": "UriLocation", "uri": "trix/assembly_meta.json"},
    "assemblyNames": ["assembly"],
}


def level_text(track_id, target, densest, *, ceiling=2_500_000, seed=42, skipped=False):
    """A level record exactly as DISPLAY_LEVEL writes it (a built level keeps `target` records), or as
    DISPLAY_SKIPPED does."""
    lines = [f"track_id\t{track_id}", f"target\t{target}", f"ceiling\t{ceiling}", f"seed\t{seed}",
             "source_contig\tctg", "source_start\t0", "source_end\t4", f"source_count\t{densest}"]
    if skipped:
        lines.append("status\tskipped")
    elif densest <= target:
        lines.append("status\tnot_needed")
    else:
        lines += ["status\tbuilt", f"probability\t{target / densest:.10f}", f"display_records\t{target}",
                  "display_contig\tctg", "display_start\t0", "display_end\t4", f"display_count\t{target}"]
    return "\n".join(lines) + "\n"


def stage(tmp_path: Path, inputs=INPUTS, densest=DENSEST, symlinks=False) -> Path:
    """Lay out exactly what JBROWSE_BUNDLE stages under inputs/."""
    real = tmp_path / "real"
    staged = tmp_path / "inputs"
    annotated = inputs["annotation"] is not None
    run = inputs["run"]
    ids = [track["track_id"] for track in inputs["tracks"]]
    levels = {
        f"levels/{track_id}.{level_tag(target)}.level.tsv":
            level_text(track_id, target, densest[track_id], ceiling=run["display_ceiling"], seed=run["display_seed"],
                       skipped=run["skip_display_tracks"])
        for track_id in ids for target in run["display_targets"]
    }
    parsed = load_levels(list(levels.values()), ids, run["display_targets"])
    config = config_from_inputs(inputs, CONTIGS, parsed)
    files = {
        "reference/assembly.fasta": ">ctg\nACGT\n",
        "reference/assembly.fasta.fai": "ctg\t4\t5\t4\t5\n",
        "contigs.json": json.dumps([[name, length] for name, length in CONTIGS.items()]),
        "versions/v1.yml": '"Q:MINIMAP2_ALIGN":\n    minimap2: 2.31-r1302\n    samtools: 1.23.1\n',
        "versions/v2.yml": '"Q:MOSDEPTH":\n    mosdepth: 0.3.14\n',
        **levels,
    }
    if annotated:
        files["annotation/features.gff3.gz"] = "gff"
        files["annotation/features.gff3.gz.tbi"] = "tbi"
        files["trix/assembly.ix"] = "index\n"
        files["trix/assembly.ixx"] = "offset\n"
        files["trix/assembly_meta.json"] = "{}\n"
        files["versions/v3.yml"] = '"Q:JBROWSE_TEXT_INDEX":\n    jbrowse: 4.3.0\n'
        config = {**config, "aggregateTextSearchAdapters": [TRIX_ADAPTER]}
    files["config.json"] = json.dumps(config)
    for item in inputs["tracks"]:
        track_id = item["track_id"]
        for suffix, text in ((".bam", "bam"), (".bam.bai", "bai"), (".flagstat.txt", FLAGSTAT)):
            files[f"alignments/{track_id}{suffix}"] = text
        mode = run["stranded_coverage"]
        scale = run["scaled_coverage"]
        for directory in ([""] if scale == "off" else ["scaled/"] if scale == "replace" else ["", "scaled/"]):
            if mode != "replace" or item["technology"] == "nanopore":
                files[f"coverage/{directory}{track_id}.bw"] = "raw bigwig"
            if mode != "off" and item["technology"] == "illumina":
                for sign in ("plus", "minus"):
                    files[f"coverage/{directory}{sign}/{track_id}.bw"] = f"{sign} bigwig"
        for level in parsed[track_id]:
            if level.status == "built":
                files[f"display/{track_id}.{level.tag}.bam"] = "display bam"
                files[f"display/{track_id}.{level.tag}.bam.bai"] = "display bai"
    for name in RESOLVERS:
        files[f"jbrowse_assets/{name}"] = (ASSETS / name).read_bytes().decode()
    for relative, text in files.items():
        target = staged / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if symlinks:
            source = real / relative
            source.parent.mkdir(parents=True, exist_ok=True)
            source.write_bytes(text.encode())
            target.symlink_to(source)
        else:
            target.write_bytes(text.encode())
    return staged


def build(tmp_path, inputs=INPUTS, **kwargs):
    staged = stage(tmp_path, inputs, **kwargs)
    out = tmp_path / f"{inputs['prefix']}.jbrowse"
    return out, qa_build_bundle.build(inputs, staged, out)


def config_of(out: Path) -> dict:
    return json.loads((out / "config.json").read_text())


def edit_json(path: Path, change) -> None:
    value = json.loads(path.read_text())
    change(value)
    path.write_text(json.dumps(value))


def edit_tracked(out: Path, relative: str, change) -> None:
    """Edit an inventoried JSON file and re-record its size and hash, so only the content checks can fire."""
    edit_json(out / relative, change)
    data = (out / relative).read_bytes()
    edit_json(out / "manifest.json", lambda m: next(r for r in m["files"] if r["path"] == relative).update(
        size=len(data), sha256=hashlib.sha256(data).hexdigest()))


# ---- level records ----

def test_level_records_parse():
    level = parse_level(level_text("reads-one", 1000, 3000))
    assert (level.status, level.tag, level.display_track_id) == ("built", "1k", "reads-one:display-1k")
    assert level.files == ("alignments/display/reads-one.1k.bam", "alignments/display/reads-one.1k.bam.bai")
    assert level.probability == pytest.approx(1 / 3)
    assert parse_level(level_text("long-reads-ont", 1000, 500)).status == "not_needed"


@pytest.mark.parametrize("edit, message", [
    (lambda text: text.replace("status\tnot_needed", "status\tbuilt"), "do not match status"),
    (lambda text: text + "extra\t1\n", "do not match status"),
    (lambda text: text.replace("source_count\t500", "source_count\tlots"), "non-numeric"),
    (lambda text: text.replace("ceiling\t2500000", "ceiling\t400"), "target, ceiling or seed"),
    (lambda text: text.replace("source_count\t500", "source_count\t5000"), "marked not needed"),
    (lambda text: text.replace("track_id\tlong-reads-ont", "track_id\t../x"), "Unsafe track ID"),
])
def test_rejects_malformed_not_needed_levels(edit, message):
    with pytest.raises(ValidationError, match=message):
        parse_level(edit(level_text("long-reads-ont", 1000, 500)))


def test_rejects_built_levels_that_break_the_policy():
    base = level_text("reads-one", 1000, 3000)
    with pytest.raises(ValidationError, match="exceeds the ceiling"):
        parse_level(base.replace("display_count\t1000", "display_count\t2600000"))
    with pytest.raises(ValidationError, match="expected target / densest"):
        parse_level(base.replace("probability\t0.3333333333", "probability\t0.5000000000"))
    with pytest.raises(ValidationError, match="not above the target"):
        parse_level(base.replace("source_count\t3000", "source_count\t900"))


def test_load_levels_needs_one_level_per_track_and_target():
    with pytest.raises(ValidationError, match="do not match tracks"):
        load_levels([level_text("reads-one", 1000, 3000)], ["reads-one"], [1000, 5000])
    with pytest.raises(ValidationError, match="more than once"):
        load_levels([level_text("reads-one", 1000, 3000)] * 2, ["reads-one"], [1000])


# ---- config and bundle ----

def test_config_cli_writes_the_expected_portable_config(tmp_path):
    staged = stage(tmp_path)
    (tmp_path / "inputs.json").write_text(json.dumps(INPUTS))
    assert qa_bundle_config.main(["--inputs", str(tmp_path / "inputs.json"), "--contigs", str(staged / "contigs.json"),
                                  "--levels", str(staged / "levels"), "--out", str(tmp_path / "config.json")]) == 0
    expected = config_from_inputs(INPUTS, CONTIGS, levels_from_dir(staged / "levels", INPUTS))
    assert json.loads((tmp_path / "config.json").read_text()) == expected


def test_builds_a_valid_schema_5_bundle(tmp_path):
    out, counts = build(tmp_path)
    manifest = validate_bundle(out)
    assert manifest["schema_version"] == 5
    assert manifest["grouped_overlays"] == []
    config = config_of(out)
    assert [track["trackId"] for track in config["tracks"]] == [
        ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID,
        "reads-one", "reads-one:display-1k", "reads-one:coverage",
        "long-reads-ont", "long-reads-ont:coverage",
    ]
    overlay = config["tracks"][1]
    assert [s["bigWigLocation"]["uri"] for s in overlay["adapter"]["subadapters"]] == [
        "coverage/reads-one.bw", "coverage/long-reads-ont.bw"]
    assert [s["name"] for s in overlay["adapter"]["subadapters"]] == ["reads one (paired)", "Long reads, ONT (single)"]
    assert overlay["displays"][0]["defaultRendering"] == "multiline"
    assert config["defaultSession"]["views"][0]["init"] == {
        "assembly": "assembly", "loc": "ctg:1..4",
        "tracks": ["assembly-ReferenceSequenceTrack", ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID, "reads-one:display-1k"],
    }
    by_id = {track["trackId"]: track for track in config["tracks"]}
    displays = [{
        "type": "LinearBasicDisplay", "displayId": "annotation-LinearBasicDisplay",
        "renderer": {
            "type": "CanvasFeatureRenderer",
            "color1": ("jexl:get(feature,'strand')==1?'#DC2A2A':"
                       "get(feature,'strand')==-1?'#4141BA':'#8C8C8C'"),
        },
    }]
    assert by_id[ANNOTATION_TRACK_ID]["displays"] == displays
    template = json.loads((out / "local.template.jbrowse").read_text())
    assert template["tracks"][0]["displays"] == displays
    assert template["tracks"][0]["adapter"]["gffGzLocation"] == {
        "locationType": "LocalPathLocation", "localPath": "__QUICKALIGN_BUNDLE_ROOT__/annotation/features.gff3.gz",
    }
    assert "unstranded features in grey." in (out / "README.txt").read_text()
    assert by_id["reads-one"]["name"] == "reads one (paired) · full"
    assert by_id["reads-one"]["category"] == ["Alignments", "Illumina", "reads one"]
    assert by_id["reads-one:display-1k"]["name"] == "reads one (paired) · display ~1k/100 kb"
    assert by_id["reads-one:display-1k"]["adapter"]["bamLocation"]["uri"] == "alignments/display/reads-one.1k.bam"
    assert by_id["long-reads-ont:coverage"]["adapter"]["bigWigLocation"]["uri"] == "coverage/long-reads-ont.bw"
    first, second = manifest["read_groups"]
    assert [level["status"] for level in first["display_levels"]] == ["built", "not_needed"]
    assert first["full"] == {"track_id": "reads-one", "over_ceiling": False,
                             "densest_window": {"contig": "ctg", "start": 0, "end": 4, "count": 3000}}
    assert first["default_track_id"] == "reads-one:display-1k"
    assert second["default_track_id"] == "long-reads-ont"
    assert manifest["display_policy"]["targets"] == [1000, 5000]
    assert manifest["display_policy"]["skip_display_tracks"] is False
    assert [group["preset"] for group in manifest["read_groups"]] == ["minimap2 sr -B4", "minimap2 map-ont"]
    assert manifest["run"]["illumina_aligner"] == "minimap2" and manifest["run"]["skip_display_tracks"] is False
    assert manifest["tool_versions"] == {"jbrowse": "4.3.0", "minimap2": "2.31-r1302", "mosdepth": "0.3.14",
                                         "samtools": "1.23.1"}
    assert sorted(p.relative_to(out).as_posix() for p in (out / "alignments").rglob("*") if p.is_file()) == [
        "alignments/display/reads-one.1k.bam", "alignments/display/reads-one.1k.bam.bai",
        "alignments/long-reads-ont.bam", "alignments/long-reads-ont.bam.bai", "alignments/long-reads-ont.flagstat.txt",
        "alignments/reads-one.bam", "alignments/reads-one.bam.bai", "alignments/reads-one.flagstat.txt",
    ]
    assert sorted(p.name for p in (out / "coverage").iterdir()) == ["long-reads-ont.bw", "reads-one.bw"]
    assert [(g["track_id"], g["mapped"], g["total"]) for g in counts["read_groups"]] == [
        ("reads-one", 3, 4), ("long-reads-ont", 3, 4)]


def test_default_track_is_full_when_the_first_target_is_not_needed(tmp_path):
    inputs = {**INPUTS, "run": {**RUN, "display_targets": [5000, 1000]}}
    out, _ = build(tmp_path, inputs)
    config = config_of(out)
    assert config["defaultSession"]["views"][0]["init"]["tracks"][-1] == "reads-one"
    assert "reads-one:display-1k" in {track["trackId"] for track in config["tracks"]}
    validate_bundle(out)


def test_full_track_over_the_ceiling_says_so(tmp_path):
    inputs = {**INPUTS, "run": {**RUN, "display_targets": [1000], "display_ceiling": 2000}}
    out, _ = build(tmp_path, inputs)
    assert validate_bundle(out)["read_groups"][0]["full"]["over_ceiling"] is True
    names = {track["trackId"]: track["name"] for track in config_of(out)["tracks"]}
    assert names["reads-one"] == "reads one (paired) · full — dense regions will not render; use a display track"
    assert names["long-reads-ont"] == "Long reads, ONT (single) · full"


def test_bwa_mem2_is_recorded_as_the_illumina_preset(tmp_path):
    out, _ = build(tmp_path, {**INPUTS, "run": {**RUN, "illumina_aligner": "bwa-mem2"}})
    manifest = validate_bundle(out)
    assert [group["preset"] for group in manifest["read_groups"]] == ["bwa-mem2 mem", "minimap2 map-ont"]
    assert manifest["run"]["illumina_aligner"] == "bwa-mem2"


# ---- --skip_display_tracks ----

def test_skipped_bundle_has_full_bams_and_coverage_but_no_display_files(tmp_path):
    out, counts = build(tmp_path, SKIPPED)
    manifest = validate_bundle(out)
    assert manifest["schema_version"] == 5
    assert manifest["display_policy"]["skip_display_tracks"] is True and manifest["run"]["skip_display_tracks"] is True
    assert manifest["display_policy"]["targets"] == [1000, 5000]
    for group in manifest["read_groups"]:
        assert group["display_levels"] == [{"target": 1000, "tag": "1k", "status": "skipped"},
                                           {"target": 5000, "tag": "5k", "status": "skipped"}]
    config = config_of(out)
    assert [track["trackId"] for track in config["tracks"]] == [
        ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID, "reads-one", "reads-one:coverage", "long-reads-ont",
        "long-reads-ont:coverage"]
    assert not (out / "alignments" / "display").exists()
    assert not [record["path"] for record in manifest["files"] if "display" in record["path"]]
    assert sorted(p.name for p in (out / "alignments").iterdir()) == [
        "long-reads-ont.bam", "long-reads-ont.bam.bai", "long-reads-ont.flagstat.txt",
        "reads-one.bam", "reads-one.bam.bai", "reads-one.flagstat.txt"]
    assert sorted(p.name for p in (out / "coverage").iterdir()) == ["long-reads-ont.bw", "reads-one.bw"]
    assert [(g["track_id"], g["mapped"], g["total"]) for g in counts["read_groups"]] == [
        ("reads-one", 3, 4), ("long-reads-ont", 3, 4)]
    readme = (out / "README.txt").read_text()
    assert "Sampled display tracks were disabled" in readme and "display ~N/100 kb" not in readme


def test_skipped_default_view_opens_the_full_bam_only_at_or_below_the_first_target(tmp_path):
    # reads-one has 3000 records in its densest window, above the first target (1000): a sampled run would have
    # opened its display track, so the skipped bundle opens no alignment track rather than the full BAM.
    out, _ = build(tmp_path / "dense", SKIPPED)
    assert config_of(out)["defaultSession"]["views"][0]["init"]["tracks"] == [
        "assembly-ReferenceSequenceTrack", ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID]
    first, second = validate_bundle(out)["read_groups"]
    assert first["default_track_id"] is None and second["default_track_id"] == "long-reads-ont"
    assert "without an alignment track" in (out / "README.txt").read_text()
    # With the first target at 5000 the same read group is below it: the full BAM is what a sampled run opens too.
    out, _ = build(tmp_path / "sparse", {**SKIPPED, "run": {**SKIPPED["run"], "display_targets": [5000, 1000]}})
    assert config_of(out)["defaultSession"]["views"][0]["init"]["tracks"][-1] == "reads-one"
    assert validate_bundle(out)["read_groups"][0]["default_track_id"] == "reads-one"
    assert "with the first read group's full alignments" in (out / "README.txt").read_text()


def test_skipped_full_track_over_the_ceiling_points_to_coverage(tmp_path):
    out, _ = build(tmp_path, {**SKIPPED, "run": {**SKIPPED["run"], "display_targets": [1000], "display_ceiling": 2000}})
    assert validate_bundle(out)["read_groups"][0]["full"]["over_ceiling"] is True
    names = {track["trackId"]: track["name"] for track in config_of(out)["tracks"]}
    assert names["reads-one"] == ("reads one (paired) · full — dense regions will not render; "
                                  "sampled display tracks disabled; use coverage")
    assert names["long-reads-ont"] == "Long reads, ONT (single) · full"


@pytest.mark.parametrize("damage, message", [
    # a level sampled by a run that did not skip
    (lambda s: (s / "levels" / "long-reads-ont.1k.level.tsv").write_text(level_text("long-reads-ont", 1000, 500)),
     "is not_needed but run.skip_display_tracks is true"),
    (lambda s: [(s / "display").mkdir(), (s / "display" / "reads-one.1k.bam").write_text("stray")],
     "do not match built levels"),
    (lambda s: (s / "levels" / "reads-one.1k.level.tsv").write_text(level_text("reads-one", 1000, 3000, seed=7, skipped=True)),
     "disagree on the density scan, ceiling or seed"),
])
def test_skipped_staging_must_be_all_skipped_and_hold_no_display_files(tmp_path, damage, message):
    staged = stage(tmp_path, SKIPPED)
    damage(staged)
    with pytest.raises(ValidationError, match=message):
        qa_build_bundle.build(SKIPPED, staged, tmp_path / "out.jbrowse")


def test_sampled_staging_rejects_a_skipped_level(tmp_path):
    staged = stage(tmp_path)
    (staged / "levels" / "long-reads-ont.1k.level.tsv").write_text(level_text("long-reads-ont", 1000, 500, skipped=True))
    with pytest.raises(ValidationError, match="is skipped but run.skip_display_tracks is false"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "out.jbrowse")


def test_staged_levels_must_carry_the_bundle_ceiling_and_seed(tmp_path):
    staged = stage(tmp_path)
    for path in (staged / "levels").glob("*.level.tsv"):
        path.write_text(path.read_text().replace("seed\t42", "seed\t7"))
    with pytest.raises(ValidationError, match="different ceiling or seed"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("tamper, message", [
    (lambda out: [(out / "alignments" / "display").mkdir(), (out / "alignments" / "display" / "x.1k.bam").write_text("stale")],
     "must not contain display files"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["display_policy"].update(skip_display_tracks=False)),
     "display_policy is inconsistent"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["run"].update(skip_display_tracks=False)),
     "run display fields disagree with display_policy"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["display_policy"].pop("skip_display_tracks")),
     "display_policy is inconsistent"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][1]["display_levels"][0].update(status="not_needed")),
     "mixes skipped and sampled display levels"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0].update(default_track_id="reads-one")),
     "inconsistent"),
])
def test_validator_detects_tampering_with_a_skipped_bundle(tmp_path, tamper, message):
    out, _ = build(tmp_path, SKIPPED)
    tamper(out)
    with pytest.raises(ValidationError, match=message):
        validate_bundle(out)


def test_unannotated_bundle_has_no_annotation_trix_or_jbrowse_version(tmp_path):
    out, _ = build(tmp_path, UNANNOTATED)
    manifest = validate_bundle(out)
    assert manifest["annotation"] is None and manifest["jbrowse"]["cli_version"] == "not used"
    assert not (out / "annotation").exists() and not (out / "trix").exists()
    config = config_of(out)
    assert "aggregateTextSearchAdapters" not in config
    assert all(track["trackId"] != ANNOTATION_TRACK_ID for track in config["tracks"])
    assert all(display["type"] != "LinearBasicDisplay"
               for track in config["tracks"] for display in track.get("displays", []))
    assert "unstranded features in grey." not in (out / "README.txt").read_text()
    assert config["defaultSession"]["views"][0]["init"]["tracks"][:2] == ["assembly-ReferenceSequenceTrack", OVERLAY_TRACK_ID]


def test_staged_symlinks_become_regular_files(tmp_path):
    out, _ = build(tmp_path, symlinks=True)
    assert not any(path.is_symlink() for path in out.rglob("*"))
    validate_bundle(out)


def test_resolvers_are_byte_copies_and_shell_resolver_is_executable(tmp_path):
    out, _ = build(tmp_path)
    for name in RESOLVERS:
        assert (out / name).read_bytes() == (ASSETS / name).read_bytes()
    assert (out / "resolve-local.sh").stat().st_mode & stat.S_IXUSR


def test_shell_resolver_localizes_every_nested_location(tmp_path):
    out, _ = build(tmp_path)
    moved = tmp_path / "moved dir $'\"&" / out.name
    shutil.copytree(out, moved)
    stdout = subprocess.run(["bash", str(moved / "resolve-local.sh")], check=True, capture_output=True, text=True).stdout
    local = json.loads(Path(stdout.strip().splitlines()[-1]).read_text())
    found, uris = [], []

    def visit(value, sink, key):
        if isinstance(value, dict):
            if key in value:
                sink.append(value[key])
            for item in value.values():
                visit(item, sink, key)
        elif isinstance(value, list):
            for item in value:
                visit(item, sink, key)

    visit(local, found, "localPath")
    visit(config_of(out), uris, "uri")
    assert len(found) == len(uris) and all(Path(path).is_file() for path in found), found
    overlay = next(track for track in local["tracks"] if track["trackId"] == OVERLAY_TRACK_ID)
    assert all(Path(s["bigWigLocation"]["localPath"]).is_file() for s in overlay["adapter"]["subadapters"])


# ---- builder refusals ----

def test_rejects_unsorted_tracks(tmp_path):
    with pytest.raises(ValidationError, match="sorted by samplesheet order"):
        build(tmp_path, {**INPUTS, "tracks": list(reversed(TRACKS))})


def test_reserved_ids_match_the_bundle_contract():
    assert {ANNOTATION_TRACK_ID, STRANDED_OVERLAY_TRACK_ID.split(":")[0]} == RESERVED_TRACK_IDS


@pytest.mark.parametrize("track_id", ["annotation", "overlay"])
def test_rejects_reserved_track_id(track_id):
    tracks = [{**TRACKS[0], "track_id": track_id}, TRACKS[1]]
    with pytest.raises(ValidationError, match="reserved"):
        qa_build_bundle.check_inputs({**INPUTS, "tracks": tracks})


@pytest.mark.parametrize("change, message", [
    (lambda i: i.update(prefix="sample\n"), "Unsafe bundle prefix"),
    (lambda i: i.update(reference={**i["reference"], "id": "../ref"}), "safe reference.id"),
    (lambda i: i.update(reference={**i["reference"], "id": 7}), "safe reference.id"),
    (lambda i: i.update(tracks=[{**TRACKS[0], "track_id": "reads/one"}, TRACKS[1]]), "Unsafe track ID"),
    (lambda i: i["run"].pop("illumina_aligner"), "run.illumina_aligner"),
    (lambda i: i["run"].update(illumina_aligner="bowtie2"), "run.illumina_aligner"),
    (lambda i: i["run"].update(display_ceiling=5000), "run.display_ceiling above every display target"),
    (lambda i: i["run"].update(display_ceiling="2500000"), "run.display_ceiling"),
    (lambda i: i["run"].update(display_seed=-1), "run.display_seed"),
    (lambda i: i["run"].update(display_seed=True), "run.display_seed"),
    (lambda i: i["run"].pop("skip_display_tracks"), "boolean run.skip_display_tracks"),
    (lambda i: i["run"].update(skip_display_tracks="false"), "boolean run.skip_display_tracks"),
])
def test_rejects_unsafe_or_incomplete_bundle_inputs(tmp_path, change, message):
    staged = stage(tmp_path)
    inputs = json.loads(json.dumps(INPUTS))
    change(inputs)
    with pytest.raises(ValidationError, match=message):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


def test_rejects_existing_outdir(tmp_path):
    staged = stage(tmp_path)
    (tmp_path / "out.jbrowse").mkdir()
    with pytest.raises(ValidationError, match="already exists"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("damage, message", [
    (lambda s: (s / "alignments" / "long-reads-ont.bam").unlink(), "do not match tracks"),
    (lambda s: (s / "levels" / "long-reads-ont.5k.level.tsv").unlink(), "Display levels do not match"),
    (lambda s: (s / "display" / "long-reads-ont.1k.bam").write_text("stray"), "do not match built levels"),
    (lambda s: (s / "coverage" / "long-reads-ont.bw").unlink(), "Staged coverage"),
    (lambda s: edit_json(s / "config.json", lambda c: c["tracks"][2].update(name="renamed")), "does not match these bundle inputs"),
    (lambda s: [p.unlink() for p in (s / "versions").iterdir()], "No versions.yml"),
])
def test_rejects_staging_that_does_not_match_the_inputs(tmp_path, damage, message):
    staged = stage(tmp_path)
    damage(staged)
    with pytest.raises(ValidationError, match=message):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "out.jbrowse")


def test_annotation_and_trix_must_agree_with_inputs(tmp_path):
    staged = stage(tmp_path)  # annotated staging
    with pytest.raises(ValidationError, match="annotation files were staged"):
        qa_build_bundle.build(UNANNOTATED, staged, tmp_path / "out.jbrowse")


# ---- validator ----

@pytest.mark.parametrize("tamper, message", [
    (lambda out: edit_tracked(out, "config.json", lambda c: c["tracks"][2].update(name="renamed")),
     "config.json does not match the manifest"),
    (lambda out: edit_json(out / "config.json", lambda c: c["tracks"][2].update(name="renamed")),
     "Size mismatch for config.json"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0]["display_levels"][0].update(probability=0.5)),
     "expected target / densest"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0].update(default_track_id="reads-one")),
     "inconsistent"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m.update(schema_version=3)), "schema_version 5"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m.update(schema_version=4)), "schema_version 5"),
    (lambda out: (out / "alignments" / "display" / "reads-one.1k.bam").unlink(), "Missing file"),
    (lambda out: (out / "coverage" / "reads-one.bw").write_text("longer bigwig"), "Size mismatch"),
    (lambda out: edit_tracked(out, "local.template.jbrowse", lambda c: c["tracks"].pop()), "Local template"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["reference"].update(id="../refA")),
     "reference.id must be a safe identifier"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["reference"].update(id=["refA"])),
     "reference.id must be a safe identifier"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0].update(preset="bowtie2")),
     "does not follow from its technology and run.illumina_aligner 'minimap2'"),
    # a legal Illumina preset, but not the one this run's aligner produces
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0].update(preset="bwa-mem2 mem")),
     "does not follow from its technology and run.illumina_aligner 'minimap2'"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][1].update(preset="minimap2 sr -B4")),
     "does not follow from its technology"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["run"].update(illumina_aligner="bwa-mem2")),
     "does not follow from its technology and run.illumina_aligner 'bwa-mem2'"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["run"].pop("illumina_aligner")),
     "run needs illumina_aligner"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["run"].pop("skip_display_tracks")),
     "run needs illumina_aligner and a boolean skip_display_tracks"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["run"].update(skip_display_tracks="false")),
     "run needs illumina_aligner and a boolean skip_display_tracks"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["run"].update(skip_display_tracks=True)),
     "run display fields disagree with display_policy"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["run"].update(display_seed=7)),
     "run display fields disagree with display_policy"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m.pop("run")), "run needs illumina_aligner"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0].update(technology="pacbio")),
     "No aligner preset for technology 'pacbio'"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0].pop("preset")), "malformed"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["display_policy"].update(seed=42.0)),
     "non-integer target, ceiling or seed"),
    (lambda out: edit_json(out / "manifest.json", lambda m: m["read_groups"][0]["display_levels"][0].update(target=True)),
     "non-integer target, ceiling or seed"),
])
def test_validator_detects_tampering(tmp_path, tamper, message):
    out, _ = build(tmp_path)
    tamper(out)
    with pytest.raises(ValidationError, match=message):
        validate_bundle(out)


def test_validator_requires_every_illumina_group_to_carry_the_run_aligner_preset(tmp_path):
    tracks = [TRACKS[0], {**TRACKS[0], "track_id": "reads-two", "label": "reads two", "order": 1}]
    out, _ = build(tmp_path, {**INPUTS, "tracks": tracks}, densest={"reads-one": 3000, "reads-two": 3000})
    assert [group["preset"] for group in validate_bundle(out)["read_groups"]] == ["minimap2 sr -B4"] * 2
    edit_json(out / "manifest.json", lambda m: m["read_groups"][1].update(preset="bwa-mem2 mem"))
    with pytest.raises(ValidationError, match="Read group reads-two has preset 'bwa-mem2 mem'"):
        validate_bundle(out)


@pytest.mark.parametrize("name", ["manifest.json", "config.json", "local.template.jbrowse"])
def test_validator_rejects_duplicate_json_fields(tmp_path, name):
    """json.loads keeps the last of two equal keys; an earlier one must not ride along unseen."""
    out, _ = build(tmp_path)
    text = (out / name).read_text()
    assert text.startswith("{")
    # The duplicate comes first, so the parsed value is unchanged and only the duplicate check can fire.
    (out / name).write_text('{"tracks": "hidden", "schema": "hidden",' + text[1:])
    if name != "manifest.json":
        data = (out / name).read_bytes()
        edit_json(out / "manifest.json", lambda m: next(r for r in m["files"] if r["path"] == name).update(
            size=len(data), sha256=hashlib.sha256(data).hexdigest()))
    with pytest.raises(ValidationError, match=f"{name} is not valid bounded UTF-8 JSON without duplicate fields"):
        validate_bundle(out)


def coverage_inputs(mode, tech="mixed", *, method="mosdepth-subtraction-v1", scale="off"):
    illumina = {**TRACKS[0], "strand_method": method if mode != "off" else ""}
    tracks = {"illumina": [illumina], "nanopore": [TRACKS[1]], "mixed": [illumina, TRACKS[1]]}[tech]
    return {**INPUTS, "annotation": None, "tracks": tracks,
            "run": {**RUN, "stranded_coverage": mode, "strandedness": "reverse", "scaled_coverage": scale}}


@pytest.mark.parametrize("size,scale", [(256, "off"), (416, "off"), (256, "add")])
def test_cohort_manifest_capacity(tmp_path, size, scale):
    inputs = coverage_inputs("add", "illumina", scale=scale)
    template = inputs["tracks"][0]
    inputs["tracks"] = [
        {**template, "track_id": f"sample-{i:03}", "label": f"Sample {i:03}", "order": i} for i in range(size)
    ]
    out, _ = build(tmp_path, inputs, densest={track["track_id"]: 10 for track in inputs["tracks"]})
    assert len(validate_bundle(out)["read_groups"]) == size


def test_manifest_limit_stays_bounded(tmp_path):
    out, _ = build(tmp_path)
    with (out / "manifest.json").open("ab") as stream:
        stream.truncate(16 * 1024**2 + 1)
    with pytest.raises(ValidationError, match="manifest.json exceeds the 16777216-byte limit"):
        validate_bundle(out)


@pytest.mark.parametrize("mode", ["off", "add", "replace"])
@pytest.mark.parametrize("tech", ["illumina", "nanopore", "mixed"])
def test_selected_coverage_products(tmp_path, mode, tech):
    inputs = coverage_inputs(mode, tech)
    out, _ = build(tmp_path, inputs, symlinks=True)
    manifest = validate_bundle(out)
    signed = mode != "off" and tech != "nanopore"
    raw_overlay = not signed or mode == "add"
    expected = {}
    if raw_overlay:
        expected["unstranded"] = OVERLAY_TRACK_ID
    if signed:
        expected["stranded"] = STRANDED_OVERLAY_TRACK_ID
    assert manifest["coverage_overlay_track_ids"] == expected
    config = config_of(out)
    visible = config["defaultSession"]["views"][0]["init"]["tracks"]
    assert visible[1] == (OVERLAY_TRACK_ID if raw_overlay else STRANDED_OVERLAY_TRACK_ID)
    tracks = {t["trackId"]: t for t in config["tracks"]}
    assert [g["track_id"] for g in manifest["read_groups"]] == [i["track_id"] for i in inputs["tracks"]]
    if signed:
        strip = manifest["read_groups"][0]["coverage"]["stranded"]
        method = inputs["tracks"][0]["strand_method"]
        assert strip["strand_method"] == method
        assert strip["strand_recipe"] == {**STRAND_METHODS[method], "selected_library": "reverse"}
        assert out.joinpath(strip["plus_file"]).read_text() == "plus bigwig"
        assert out.joinpath(strip["minus_file"]).read_text() == "minus bigwig"
        overlay = tracks[STRANDED_OVERLAY_TRACK_ID]
        sources = overlay["adapter"]["subadapters"]
        assert [source["bigWigLocation"]["uri"] for source in sources] == (
            ["coverage/plus/reads-one.bw", "coverage/minus/reads-one.bw"]
            + (["coverage/long-reads-ont.bw"] if tech == "mixed" else []))
        assert overlay["displays"][0]["scaleType"] == "linear"
    if mode == "replace" and tech != "nanopore":
        assert "unstranded" not in manifest["read_groups"][0]["coverage"]
        assert not (out / "coverage/reads-one.bw").exists()


@pytest.mark.parametrize("change,match", [
    (lambda m: m["run"].update(strandedness="forward"), "inconsistent"),
    (lambda m: m["run"].update(stranded_coverage="off"), "empty strand_method"),
    (lambda m: m["read_groups"][0]["coverage"]["stranded"].update(strand_method=None), "valid strand_method"),
    (lambda m: m["read_groups"][0]["coverage"]["stranded"].update(strand_method="unknown"), "valid strand_method"),
    (lambda m: m["read_groups"][0]["coverage"]["stranded"].update(plus_file="coverage/reads-one.bw"), "inconsistent"),
    (lambda m: m["read_groups"][0]["coverage"]["stranded"].pop("minus_file"), "inconsistent"),
    (lambda m: m["read_groups"][0]["coverage"]["stranded"].update(strand_recipe={}), "inconsistent"),
    (lambda m: m["coverage_overlay_track_ids"].pop("stranded"), "coverage_overlay_track_ids"),
    (lambda m: m.update(files=[r for r in m["files"] if r["path"] != "coverage/minus/reads-one.bw"]), "missing"),
])
def test_stranded_manifest_tampering(tmp_path, change, match):
    out, _ = build(tmp_path, coverage_inputs("add"))
    edit_json(out / "manifest.json", change)
    with pytest.raises(ValidationError, match=match):
        validate_bundle(out)


@pytest.mark.parametrize("change", [
    lambda c: c["defaultSession"]["views"][0]["init"]["tracks"].__setitem__(1, STRANDED_OVERLAY_TRACK_ID),
    lambda c: next(t for t in c["tracks"] if t["trackId"] == STRANDED_OVERLAY_TRACK_ID)["adapter"]["subadapters"].pop(),
])
def test_stranded_config_tampering(tmp_path, change):
    out, _ = build(tmp_path, coverage_inputs("add"))
    edit_tracked(out, "config.json", change)
    with pytest.raises(ValidationError, match="config.json does not match"):
        validate_bundle(out)


def test_stale_signed_bigwig_and_nested_template_rejected(tmp_path):
    out, _ = build(tmp_path, coverage_inputs("replace"))
    stale = out / "coverage/.DS_Store"
    stale.write_text("stale")
    with pytest.raises(ValidationError, match="Coverage product files"):
        validate_bundle(out)
    stale.unlink()
    edit_tracked(out, "local.template.jbrowse", lambda c: c["tracks"][0]["adapter"]["subadapters"][0]
                 ["bigWigLocation"].update(localPath="/outside/reads-one.bw"))
    with pytest.raises(ValidationError, match="Local template"):
        validate_bundle(out)


@pytest.mark.parametrize("mode,method", [("off", None), ("off", "other"), ("add", ""), ("add", None)])
def test_check_inputs_requires_method_or_exact_sentinel(mode, method):
    inputs = coverage_inputs(mode)
    inputs["tracks"][0] = {**inputs["tracks"][0], "strand_method": method}
    with pytest.raises(ValidationError, match="strand_method"):
        qa_build_bundle.check_inputs(inputs)


def test_config_rejects_overlay_id_collision(tmp_path):
    out, _ = build(tmp_path, coverage_inputs("add"))
    signed, ont = tracks_from_manifest(validate_bundle(out))
    collision = replace(signed, track_id="overlay", coverage=replace(signed.coverage, track_id="overlay"))
    with pytest.raises(ValidationError, match="duplicate track IDs"):
        make_config(CONTIGS, None, (collision, ont), [])

    edit_tracked(out, "config.json", lambda config: config["tracks"].append(config["tracks"][0]))
    with pytest.raises(ValidationError, match="duplicate track IDs"):
        validate_bundle(out)


def test_bundle_reads_two_methods_for_the_same_layout(tmp_path, monkeypatch):
    active = coverage_inputs("add")["tracks"][0]["strand_method"]
    legacy = "legacy-paired"
    monkeypatch.setitem(STRAND_METHODS, legacy, STRAND_METHODS[active])
    for method in (legacy, active):
        out, _ = build(tmp_path / method, coverage_inputs("add", method=method))
        assert validate_bundle(out)["read_groups"][0]["coverage"]["stranded"]["strand_method"] == method


FORM_KEYS = {
    "U": ("unstranded", "coverage", ("",)),
    "S": ("stranded", "coverage-stranded", ("plus/", "minus/")),
    "u": ("unstranded_scaled", "coverage-scaled", ("scaled/",)),
    "s": ("stranded_scaled", "coverage-stranded-scaled", ("scaled/plus/", "scaled/minus/")),
}
COUNTING_SEMANTICS = (
    "mosdepth CIGAR-aligned bases from the full BAM, excluding unmapped, secondary, QC-fail and duplicate "
    "records (flag 1796). Eligible supplementary records count individually. The pinned version corrects "
    "overlaps between eligible primary proper mates on the same contig, with a known undercount beyond the "
    "shorter mate in contained pairs. Nonproper mate overlaps count twice. A deletion contributes zero bases "
    "from that read, and the other mate can still cover it."
)
RAW_PRECISION = "BigWig stores binary32 scores. Integer depths above 2^24 (16,777,216) can round."
STRAND_INTEGER_SUM = "The counting seam always preserves plus + |minus| = unstranded exactly in integers."
RAW_STRAND_SUM = "In published raw BigWigs the equality is exact at loci with unstranded depth at most 2^24."
SCALED_PRECISION = (
    "Each stored score is depth x 10^6 / N, rounded to binary64 and then to the binary32 BigWig stores. "
    "For N < 2^29 reads this is the binary32 nearest the exact quotient. Scaled plus, minus and unstranded "
    "scores are rounded independently, so plus + |minus| matches unstranded only to binary32 precision."
)
SCALING_METHOD = (
    "N counts primary mapped QC-passing nonduplicate read records in this reference's BAM for this read group "
    "(exclude flags 3844). A pair with both ends qualifying contributes two. Depth excludes flags 1796 and can "
    "include supplementary alignments. One denominator serves the total and both signs. The factor is informational. "
    "Zero qualifying records produce zero scaled depth. "
    "This scaling does not correct for rRNA or other composition effects."
)
SUPPLIED_UNIT = "depth × supplied scale factor"
SUPPLIED_METHOD = (
    "Each raw depth is multiplied by a scale factor that the user supplied for this read group and reference. "
    "It replaces depth-per-million scaling. quickalign does not derive or check it. One factor serves the total and both signs."
)
SUPPLIED_PRECISION = (
    "Each stored score is depth x the supplied factor, rounded to binary64 and then to the binary32 BigWig stores. "
    "Scaled plus, minus and unstranded scores are rounded independently, so plus + |minus| matches unstranded "
    "only to binary32 precision."
)
FORM_SEMANTICS = {
    "U": (COUNTING_SEMANTICS, RAW_PRECISION),
    "S": (COUNTING_SEMANTICS, RAW_PRECISION, STRAND_INTEGER_SUM, RAW_STRAND_SUM),
    "u": (COUNTING_SEMANTICS, SCALED_PRECISION),
    "s": (COUNTING_SEMANTICS, STRAND_INTEGER_SUM, SCALED_PRECISION),
}


@pytest.mark.parametrize("mode,scale", [("off", "off"), ("add", "off"), ("add", "add")])
def test_raw_coverage_config_pin(tmp_path, mode, scale):
    out, _ = build(tmp_path, coverage_inputs(mode, scale=scale))
    config = config_of(out)
    raw_sources = [
        ("reads one (paired)", "coverage/reads-one.bw"),
        ("Long reads, ONT (single)", "coverage/long-reads-ont.bw"),
    ]
    signed_sources = [
        ("+ reads one (paired)" + " " * 20, "coverage/plus/reads-one.bw"),
        ("− reads one (paired)" + " " * 20, "coverage/minus/reads-one.bw"),
    ]
    expected = [
        ("overlay:coverage", "Coverage (all read groups)", "MultiQuantitativeTrack", "MultiWiggleAdapter",
         [{"type": "MultiLinearWiggleDisplay", "displayId": "overlay:coverage-MultiLinearWiggleDisplay",
           "defaultRendering": "multiline"}], raw_sources),
        ("overlay:coverage-stranded", "Stranded coverage (all read groups)", "MultiQuantitativeTrack",
         "MultiWiggleAdapter", [{"type": "MultiLinearWiggleDisplay",
                                "displayId": "overlay:coverage-stranded-MultiLinearWiggleDisplay",
                                "defaultRendering": "multiline", "scaleType": "linear"}],
         [*signed_sources, ("± Long reads, ONT (single)" + " " * 26, "coverage/long-reads-ont.bw")]),
        ("reads-one:coverage", "reads one (paired) · coverage (all reads)", "QuantitativeTrack",
         "BigWigAdapter", [], [(None, "coverage/reads-one.bw")]),
        ("reads-one:coverage-stranded", "reads one (paired) · stranded coverage", "MultiQuantitativeTrack",
         "MultiWiggleAdapter", [{"type": "MultiLinearWiggleDisplay",
                                "displayId": "reads-one:coverage-stranded-MultiLinearWiggleDisplay",
                                "defaultRendering": "multiline", "scaleType": "linear"}], signed_sources),
        ("long-reads-ont:coverage", "Long reads, ONT (single) · coverage (all reads)", "QuantitativeTrack",
         "BigWigAdapter", [], [(None, "coverage/long-reads-ont.bw")]),
    ]
    if mode == "off":
        expected = [entry for entry in expected if not entry[0].endswith("-stranded")]
    actual = []
    for track in config["tracks"]:
        track_id = track["trackId"]
        if track["type"] == "AlignmentsTrack" or track_id.endswith("-scaled"):
            continue
        adapter = track["adapter"]
        sources = adapter.get("subadapters", [adapter])
        assert all(source["type"] == "BigWigAdapter" for source in sources)
        actual.append((track_id, track["name"], track["type"], adapter["type"], track.get("displays", []),
                       [(source.get("name"), source["bigWigLocation"]["uri"]) for source in sources]))
    assert actual == expected
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == [
        "assembly-ReferenceSequenceTrack", "overlay:coverage", "reads-one:display-1k",
    ]


@pytest.mark.parametrize("mode,scale,illumina,ont,supplied", [
    (mode, scale, illumina, ont, supplied)
    for mode, scale, illumina, ont in (
        ("off", "off", "U", "U"),
        ("off", "add", "Uu", "Uu"),
        ("off", "replace", "u", "u"),
        ("add", "off", "US", "U"),
        ("add", "add", "USus", "Uu"),
        ("add", "replace", "us", "u"),
        ("replace", "off", "S", "U"),
        ("replace", "add", "Ss", "Uu"),
        ("replace", "replace", "s", "u"),
    )
    for supplied in ([False] if scale == "off" else [False, True])
])
@pytest.mark.parametrize("tech", ["illumina", "mixed", "nanopore"])
def test_scaled_coverage_matrix(tmp_path, mode, scale, illumina, ont, tech, supplied):
    inputs = coverage_inputs(mode, tech, scale=scale)
    factors = {"reads-one": 0.0412, "long-reads-ont": 1e12}
    if supplied:
        inputs["tracks"] = [{**track, "scale_factor": factors[track["track_id"]]} for track in inputs["tracks"]]
    out, _ = build(tmp_path / "matrix", inputs)
    unit = SUPPLIED_UNIT if supplied else "depth per million mapped reads"
    manifest = validate_bundle(out)
    config = config_of(out)
    tracks = {t["trackId"]: t for t in config["tracks"]}
    expected = {FORM_KEYS[f][0]: "overlay:" + FORM_KEYS[f][1] for f in (ont if tech == "nanopore" else illumina)}
    assert manifest["coverage_overlay_track_ids"] == expected
    assert config["defaultSession"]["views"][0]["init"]["tracks"][1] == next(iter(expected.values()))
    files = set()
    for group in manifest["read_groups"]:
        track_id = group["track_id"]
        forms = ont if group["technology"] == "nanopore" else illumina
        assert set(group["coverage"]) == {FORM_KEYS[f][0] for f in forms}
        assert group["counts"] == {"mapped": 3, "total": 4}
        if scale == "off":
            assert "coverage_scaling" not in group
        elif supplied:
            assert group["coverage_scaling"] == {"source": "supplied", "factor": factors[track_id],
                                                 "unit": SUPPLIED_UNIT, "method": SUPPLIED_METHOD}
        else:
            info = group["coverage_scaling"]
            assert set(info) == {"n", "factor", "unit", "method"}
            assert info["n"] == 2 and info["factor"] == 500_000
            assert info["unit"] == "depth per million mapped reads"
            assert "3844" in info["method"] and "1796" in info["method"]
            assert "This scaling does not correct for rRNA or other composition effects." in info["method"]
        for form in forms:
            key, suffix, dirs = FORM_KEYS[form]
            record = group["coverage"][key]
            paths = [f"coverage/{directory}{track_id}.bw" for directory in dirs]
            files.update(paths)
            assert record["track_id"] == f"{track_id}:{suffix}"
            assert record["tool"] == "mosdepth" and record["flag_filter"] == 1796
            semantics = " ".join(FORM_SEMANTICS[form])
            if supplied:
                semantics = semantics.replace(SCALED_PRECISION, SUPPLIED_PRECISION)
            assert record["semantics"] == semantics
            assert ([record["plus_file"], record["minus_file"]] if len(dirs) == 2 else [record["file"]]) == paths
            track = tracks[record["track_id"]]
            if supplied and form.islower():
                assert track["metadata"] == {"scaleFactor": factors[track_id]}
            else:
                assert "metadata" not in track
            if form.islower():
                assert unit in track["name"]
                if form == "u":
                    assert track["type"] == "QuantitativeTrack"
    assert files == {p.relative_to(out).as_posix() for p in (out / "coverage").rglob("*.bw")}
    for form, track_id in expected.items():
        assert "metadata" not in tracks[track_id]
        if form.endswith("_scaled"):
            assert unit in tracks[track_id]["name"]
    if "stranded_scaled" in expected and tech == "mixed":
        sources = tracks[expected["stranded_scaled"]]["adapter"]["subadapters"]
        assert [source["bigWigLocation"]["uri"] for source in sources] == [
            "coverage/scaled/plus/reads-one.bw", "coverage/scaled/minus/reads-one.bw",
            "coverage/scaled/long-reads-ont.bw",
        ]
        assert sources[-1]["name"] == "± Long reads, ONT (single)" + " " * 26


@pytest.mark.parametrize("mode,scale,raw,stranded", [
    ("off", "off", True, False),
    ("add", "off", True, True),
    ("off", "add", True, False),
    ("add", "add", True, True),
    ("add", "replace", False, True),
])
def test_coverage_readme_statements(tmp_path, mode, scale, raw, stranded):
    out, _ = build(tmp_path, coverage_inputs(mode, scale=scale))
    readme = (out / "README.txt").read_text()
    assert readme.count(COUNTING_SEMANTICS) == 1
    assert readme.count(STRAND_INTEGER_SUM) == int(stranded)
    assert readme.count(RAW_STRAND_SUM) == int(raw and stranded)
    assert "In published BigWigs the equality is exact" not in readme
    assert readme.count(f"Raw precision. {RAW_PRECISION}") == int(raw)
    assert readme.count(f"Scaled precision. {SCALED_PRECISION}") == int(scale != "off")
    assert readme.count(SCALING_METHOD) == int(scale != "off")


@pytest.mark.parametrize("scale,change,match", [
    ("off", lambda m, g: m["run"].pop("scaled_coverage"), "run.scaled_coverage"),
    ("off", lambda m, g: m["run"].update(scaled_coverage=True), "run.scaled_coverage"),
    ("off", lambda m, g: g.update(coverage_scaling={"n": 2}), "inconsistent"),
    ("replace", lambda m, g: g.pop("coverage_scaling"), "coverage_scaling"),
    ("replace", lambda m, g: g["coverage_scaling"].update(n=2.0), "coverage_scaling"),
    pytest.param("replace", lambda m, g: g["coverage_scaling"].update(factor=500_001.0), "coverage_scaling",
                 id="wrong-factor"),
    pytest.param("replace", lambda m, g: g["coverage_scaling"].update(n=4, factor=250_000.0), "coverage_scaling",
                 id="coordinated-n-and-factor"),
    ("replace", lambda m, g: g["coverage"]["stranded_scaled"].update(strand_recipe={}), "inconsistent"),
    ("replace", lambda m, g: g["coverage"]["stranded_scaled"].update(plus_file="coverage/plus/reads-one.bw"),
     "inconsistent"),
])
def test_scaled_manifest_tampering(tmp_path, scale, change, match):
    out, _ = build(tmp_path, coverage_inputs("add", scale=scale))
    edit_json(out / "manifest.json", lambda m: change(m, m["read_groups"][0]))
    with pytest.raises(ValidationError, match=match):
        validate_bundle(out)


@pytest.mark.parametrize("factor", [500_000, 500_000.0], ids=["integer", "float"])
def test_integral_scaling_factor_json_spelling(tmp_path, factor):
    out, _ = build(tmp_path, coverage_inputs("off", scale="add"))
    edit_json(out / "manifest.json", lambda m: m["read_groups"][0]["coverage_scaling"].update(factor=factor))
    result = validate_bundle(out)["read_groups"][0]["coverage_scaling"]
    assert result["factor"] == factor and type(result["factor"]) is type(factor)


@pytest.mark.parametrize("field,n", [("n", 1), ("factor", 1_000_000)])
def test_scaling_numbers_reject_equal_booleans(tmp_path, field, n):
    inputs = coverage_inputs("off", scale="replace")
    staged = stage(tmp_path, inputs)
    (staged / "alignments/reads-one.flagstat.txt").write_text(
        FLAGSTAT.replace("2 + 0 primary mapped", f"{n} + 0 primary mapped")
    )
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    edit_json(out / "manifest.json", lambda m: m["read_groups"][0]["coverage_scaling"].update({field: True}))
    with pytest.raises(ValidationError, match="coverage_scaling"):
        validate_bundle(out)


@pytest.mark.parametrize("scale", ["off", "replace"])
def test_bundle_denominator_zero_or_unused(tmp_path, scale):
    inputs = coverage_inputs("off", scale=scale)
    staged = stage(tmp_path, inputs)
    report = staged / "alignments/reads-one.flagstat.txt"
    report.write_text(FLAGSTAT.replace("2 + 0 primary mapped", "0 + 0 primary mapped")
                      if scale == "replace" else FLAGSTAT.replace("0 + 0 primary duplicates\n", ""))
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    group = validate_bundle(out)["read_groups"][0]
    assert group["counts"] == {"mapped": 3, "total": 4}
    if scale == "replace":
        assert group["coverage_scaling"]["n"] == 0
        assert group["coverage_scaling"]["factor"] is None
    else:
        assert "coverage_scaling" not in group


GROUPED = [
    {"name": "Team!", "members": [
        {"track_id": "long-reads-ont", "group": "Long", "color": "#959609"},
        {"track_id": "reads-one", "group": "Short", "color": "#458bfe"},
    ]},
    {"name": "team?", "members": [
        {"track_id": "long-reads-ont", "group": "Long", "color": "#959609"},
    ]},
]
GROUPED_IDS = ["overlay:group:Team!", "overlay:group:team?"]


def supplied_inputs(scale="add"):
    inputs = coverage_inputs("add", scale=scale)
    return {**inputs, "grouped_overlays": GROUPED, "tracks": [
        {**track, "scale_factor": factor} for track, factor in zip(inputs["tracks"], (0.0412, 1), strict=True)
    ]}


def test_supplied_factors_build_with_primary_duplicates(tmp_path):
    inputs = supplied_inputs()
    staged = stage(tmp_path, inputs)
    for report in (staged / "alignments").glob("*.flagstat.txt"):
        report.write_text(FLAGSTAT.replace("0 + 0 primary duplicates", "1 + 0 primary duplicates"))
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    manifest = validate_bundle(out)
    assert all(track.n is None for track in tracks_from_manifest(manifest))
    config_tracks = config_of(out)["tracks"]
    assert all("metadata" not in track for track in config_tracks if track["trackId"] in GROUPED_IDS)
    titles = {track["trackId"]: track["name"] for track in config_tracks}
    assert titles[GROUPED_IDS[0]] == f"Team! · stranded coverage · {SUPPLIED_UNIT}"
    assert titles[GROUPED_IDS[1]] == f"team? · coverage · {SUPPLIED_UNIT}"
    assert titles["overlay:coverage-scaled"].endswith(SUPPLIED_UNIT)
    assert titles["overlay:coverage-stranded-scaled"].endswith(SUPPLIED_UNIT)
    semantics = [record["semantics"] for group in manifest["read_groups"] for record in group["coverage"].values()]
    for name in ("README.txt", "README.html"):
        readme = (out / name).read_text()
        assert "The coverage_scaling record in manifest.json gives each read group's supplied factor." in readme
        assert SUPPLIED_PRECISION in readme and SUPPLIED_METHOD in readme
        assert titles[GROUPED_IDS[0]] in readme and titles[GROUPED_IDS[1]] in readme
        for text in (readme, *titles.values(), *semantics):
            assert all(phrase not in text for phrase in ("10^6", "1000000 /", "N counts", "gives N", "For N", "per million"))


@pytest.mark.parametrize("scale,change,match", [
    ("off", lambda tracks: None, "scale_factor.*scaled_coverage"),
    ("add", lambda tracks: tracks[0].pop("scale_factor"), "scale_factor.*all read groups"),
    ("add", lambda tracks: tracks[0].update(scale_factor=True), "scale_factor.*1e-12 to 1e12"),
])
def test_invalid_supplied_factor_inputs(scale, change, match):
    inputs = supplied_inputs(scale)
    change(inputs["tracks"])
    with pytest.raises(ValidationError, match=match):
        qa_build_bundle.check_inputs(inputs)


@pytest.mark.parametrize("change", [
    lambda g: g.pop("coverage_scaling"),
    lambda g: g["coverage_scaling"].pop("factor"),
    lambda g: g["coverage_scaling"].pop("source"),
    lambda g: g["coverage_scaling"].pop("unit"),
    lambda g: g["coverage_scaling"].update(source="inferred"),
    lambda g: g["coverage_scaling"].update(n=2),
    lambda g: g["coverage_scaling"].update(extra=1),
    lambda g: g["coverage_scaling"].update(unit="depth"),
    lambda g: g["coverage_scaling"].update(factor="1"),
    lambda g: g["coverage_scaling"].update(factor=True),
    lambda g: g["coverage_scaling"].update(factor=1e-13),
    lambda g: g["coverage_scaling"].update(factor=1e13),
    lambda g: g["coverage_scaling"].update(factor=float("nan")),
    lambda g: g["coverage_scaling"].update(factor=float("inf")),
    lambda g: g.update(coverage_scaling={"n": 2, "unit": "depth per million mapped reads",
                                         "factor": 500_000, "method": SCALING_METHOD}),
])
def test_supplied_factor_manifest_tampering(tmp_path, change):
    out, _ = build(tmp_path, supplied_inputs())
    edit_json(out / "manifest.json", lambda m: change(m["read_groups"][0]))
    with pytest.raises(ValidationError, match="scale_factor|coverage_scaling|read group.*inconsistent"):
        validate_bundle(out)


def test_supplied_factor_value_tampering(tmp_path):
    out, _ = build(tmp_path, supplied_inputs())
    edit_json(out / "manifest.json", lambda m: m["read_groups"][0]["coverage_scaling"].update(factor=0.875))
    with pytest.raises(ValidationError, match=r"config\.json does not match the manifest"):
        validate_bundle(out)


def test_supplied_factor_title_tampering(tmp_path):
    out, _ = build(tmp_path, supplied_inputs())
    edit_tracked(out, "config.json", lambda c: next(t for t in c["tracks"] if t["trackId"] == GROUPED_IDS[0])
                 .update(name="Team! · depth per million mapped reads"))
    with pytest.raises(ValidationError, match="config.json does not match the manifest"):
        validate_bundle(out)


@pytest.mark.parametrize("mode", ["off", "add", "replace"])
@pytest.mark.parametrize("scale", ["off", "add", "replace"])
def test_grouped_coverage_uses_member_forms(tmp_path, mode, scale):
    inputs = {**coverage_inputs(mode, scale=scale), "annotation": INPUTS["annotation"], "grouped_overlays": GROUPED}
    out, _ = build(tmp_path, inputs)
    manifest = validate_bundle(out)
    assert manifest["grouped_overlays"] == GROUPED
    config = config_of(out)
    assert config["defaultSession"]["views"][0]["init"] == {
        "assembly": "assembly", "loc": "ctg:1..4",
        "tracks": ["assembly-ReferenceSequenceTrack", "annotation", *GROUPED_IDS, "reads-one:display-1k"],
    }
    all_samples_ids = set(manifest["coverage_overlay_track_ids"].values())
    first_grouped = 1 + len(all_samples_ids)
    assert {track["trackId"] for track in config["tracks"][1:first_grouped]} == all_samples_ids
    all_samples = config["tracks"][1:first_grouped]
    assert all("height" not in track["displays"][0] for track in all_samples)
    grouped = config["tracks"][first_grouped:first_grouped + 2]
    assert [track["trackId"] for track in grouped] == GROUPED_IDS
    directory = "coverage/" if scale == "off" else "coverage/scaled/"
    unit = "" if scale == "off" else " · depth per million mapped reads"
    ont_uri = directory + "long-reads-ont.bw"
    signed = mode != "off"
    assert [track["name"] for track in grouped] == [
        "Team! · " + ("stranded coverage" if signed else "coverage") + unit, "team? · coverage" + unit,
    ]
    expected = [
        [("± Long reads, ONT · Long" if signed else "Long reads, ONT · Long", "Long", "#959609", ont_uri)],
        [("Long reads, ONT · Long", "Long", "#959609", ont_uri)],
    ]
    if signed:
        expected[0] += [
            ("+ reads one · Short", "Short", "#458bfe", directory + "plus/reads-one.bw"),
            ("− reads one · Short", "Short", "#458bfe", directory + "minus/reads-one.bw"),
        ]
    else:
        expected[0].append(("reads one · Short", "Short", "#458bfe", directory + "reads-one.bw"))
    for index, (track, sources) in enumerate(zip(grouped, expected, strict=True)):
        assert track["displays"] == [{
            "type": "MultiLinearWiggleDisplay", "displayId": GROUPED_IDS[index] + "-MultiLinearWiggleDisplay",
            "defaultRendering": "multiline", "height": 200, **({"scaleType": "linear"} if signed and index == 0 else {}),
        }]
        assert [(a["name"], a["group"], a["color"], a["bigWigLocation"]["uri"])
                for a in track["adapter"]["subadapters"]] == [
            (text + " " * len(text), group, color, uri) for text, group, color, uri in sources
        ]


@pytest.mark.parametrize("members,height", [(8, 200), (9, 224)])
def test_grouped_legend_height(tmp_path, members, height):
    inputs = coverage_inputs("replace", "illumina")
    inputs["tracks"] = [{**inputs["tracks"][0], "track_id": f"rep-{n}", "label": f"Replicate {n}", "order": n}
                        for n in range(members)]
    inputs["grouped_overlays"] = [{"name": "Replicates", "members": [
        {"track_id": track["track_id"], "group": "Treatment", "color": "#458bfe"} for track in inputs["tracks"]
    ]}]
    out, _ = build(tmp_path, inputs, densest={track["track_id"]: 10 for track in inputs["tracks"]})
    overlay = next(track for track in config_of(out)["tracks"] if track["trackId"] == "overlay:group:Replicates")
    assert len(overlay["adapter"]["subadapters"]) == members * 2
    assert overlay["displays"][0]["height"] == height


def test_grouped_default_without_alignment(tmp_path):
    inputs = {**SKIPPED, "grouped_overlays": GROUPED}
    out, _ = build(tmp_path, inputs)
    assert config_of(out)["defaultSession"]["views"][0]["init"]["tracks"] == [
        "assembly-ReferenceSequenceTrack", "annotation", *GROUPED_IDS,
    ]


@pytest.mark.parametrize("change", [
    lambda record: record.pop("grouped_overlays"),
    lambda record: record.update(grouped_overlays={}),
    lambda record: record["grouped_overlays"][0].update(extra=True),
    lambda record: record["grouped_overlays"][0].update(name=""),
    lambda record: record["grouped_overlays"][0].update(members=[]),
    lambda record: record["grouped_overlays"][1].update(name="Team!"),
    lambda record: record["grouped_overlays"][0]["members"][0].pop("group"),
    lambda record: record["grouped_overlays"][0]["members"][0].update(group=" "),
    lambda record: record["grouped_overlays"][0]["members"][0].update(track_id=[]),
    lambda record: record["grouped_overlays"][0]["members"][0].update(track_id="absent"),
    lambda record: record["grouped_overlays"][0]["members"][0].update(track_id="reads-one"),
    lambda record: record["grouped_overlays"][0]["members"][0].update(color="#ABCDEF"),
])
def test_invalid_grouped_records(tmp_path, change):
    inputs = {**UNANNOTATED, "grouped_overlays": deepcopy(GROUPED)}
    out, _ = build(tmp_path, inputs)
    change(inputs)
    with pytest.raises(ValidationError, match="grouped_overlays"):
        qa_build_bundle.check_inputs(inputs)
    edit_json(out / "manifest.json", change)
    with pytest.raises(ValidationError, match="grouped_overlays"):
        validate_bundle(out)


@pytest.mark.parametrize("change", [
    lambda manifest: manifest["grouped_overlays"].reverse(),
    lambda manifest: manifest["grouped_overlays"][0]["members"].reverse(),
    lambda manifest: manifest["grouped_overlays"][0]["members"][0].update(color="#ffffff"),
])
def test_grouped_manifest_rebuilds_config(tmp_path, change):
    out, _ = build(tmp_path, {**UNANNOTATED, "grouped_overlays": GROUPED})
    edit_json(out / "manifest.json", change)
    with pytest.raises(ValidationError, match="config.json does not match the manifest"):
        validate_bundle(out)


def test_grouped_config_and_template_must_match_intact_manifest(tmp_path):
    out, _ = build(tmp_path, {**UNANNOTATED, "grouped_overlays": GROUPED})
    config = config_of(out)
    defaults = config["defaultSession"]["views"][0]["init"]["tracks"]
    defaults[1:3] = reversed(defaults[1:3])
    (out / "config.json").write_bytes(_json_bytes(config))
    (out / "local.template.jbrowse").write_bytes(_json_bytes(_localize_config(config)))
    with pytest.raises(ValidationError, match="config.json does not match the manifest"):
        validate_bundle(out)


@pytest.mark.parametrize("skipped", [False, True])
def test_grouped_readme_names_the_opened_overlays(tmp_path, skipped):
    inputs = coverage_inputs("add", scale="add")
    inputs["run"]["skip_display_tracks"] = skipped
    statement = ("Each group has one hue and each member one shade. After eight hues or four shades, colours repeat. "
                 "The legend names every line.")
    for projection, mode in ((GROUPED, "grouped"), ([], "empty")):
        out, _ = build(tmp_path / mode, {**inputs, "grouped_overlays": projection})
        for relative in ("README.txt", "README.html"):
            readme = (out / relative).read_text()
            if projection:
                assert "the groups overlays" in readme
                assert "Team! · stranded coverage · depth per million mapped reads" in readme
                assert "team? · coverage · depth per million mapped reads" in readme
                assert "All-samples overlays are available in the track selector." in readme
                assert statement in readme
                assert "plus (+)" in readme and "minus (−)" in readme and "unstranded line (±)" in readme
            else:
                assert "The initial view opens the raw unstranded overlay for all read groups." in readme
                assert statement not in readme
