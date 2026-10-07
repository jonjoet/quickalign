import hashlib
import json
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

import qa_build_bundle
import qa_bundle_config
from qa_bundle import (ANNOTATION_TRACK_ID, OVERLAY_TRACK_ID, config_from_inputs, levels_from_dir, load_levels,
                       parse_level, validate_bundle)
from qa_common import RESERVED_TRACK_IDS, ValidationError, level_tag

BIN = Path(__file__).resolve().parents[2] / "bin"
ASSETS = BIN.parent / "assets" / "jbrowse"
RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
CONTIGS = {"ctg": 4}
TRACKS = [
    {"track_id": "reads-one", "label": "reads one", "technology": "illumina", "layout": "paired",
     "read_names": ["R 1.fastq.gz", "R 2.fastq.gz"], "order": 0},
    {"track_id": "long-reads-ont", "label": "Long reads, ONT", "technology": "nanopore", "layout": "single",
     "read_names": ["ont.fq"], "order": 1},
]
FLAGSTAT = ("4 + 0 in total (QC-passed reads + QC-failed reads)\n"
            "3 + 0 primary mapped (75.00% : N/A)\n3 + 0 mapped (75.00% : N/A)\n")
RUN = {"engine": "nextflow", "pipeline_version": "0.3.0", "nextflow_version": "26.04.6",
       "sort_memory_per_worker": "256M", "display_targets": [1000, 5000], "display_ceiling": 2_500_000,
       "display_seed": 42}
INPUTS = {
    "prefix": "sample_refA",
    "reference": {"id": "refA", "display_name": "ref original.fa", "order": 0},
    "annotation": {"display_name": "genes original.gff3"},
    "tracks": TRACKS,
    "run": RUN,
}
UNANNOTATED = {**INPUTS, "prefix": "sample_refC", "annotation": None}
# Densest-window counts: reads-one is above the 1000 target (level 1k built), long-reads-ont below both.
DENSEST = {"reads-one": 3000, "long-reads-ont": 500}
TRIX_ADAPTER = {
    "type": "TrixTextSearchAdapter", "textSearchAdapterId": "assembly-index",
    "ixFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ix"},
    "ixxFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ixx"},
    "metaFilePath": {"locationType": "UriLocation", "uri": "trix/assembly_meta.json"},
    "assemblyNames": ["assembly"],
}


def level_text(track_id, target, densest, *, ceiling=2_500_000, seed=42):
    """A level record exactly as DISPLAY_LEVEL writes it; a built level keeps `target` records."""
    lines = [f"track_id\t{track_id}", f"target\t{target}", f"ceiling\t{ceiling}", f"seed\t{seed}",
             "source_contig\tctg", "source_start\t0", "source_end\t4", f"source_count\t{densest}"]
    if densest <= target:
        lines.append("status\tnot_needed")
    else:
        lines += ["status\tbuilt", f"probability\t{target / densest:.10f}", f"display_records\t{target}",
                  "display_contig\tctg", "display_start\t0", "display_end\t4", f"display_count\t{target}"]
    return "\n".join(lines) + "\n"


def stage(tmp_path: Path, inputs=INPUTS, densest=DENSEST, symlinks=False, analyses=None) -> Path:
    """Lay out exactly what JBROWSE_BUNDLE stages under inputs/."""
    real = tmp_path / "real"
    staged = tmp_path / "inputs"
    annotated = inputs["annotation"] is not None
    run = inputs["run"]
    ids = [track["track_id"] for track in inputs["tracks"]]
    levels = {
        f"levels/{track_id}.{level_tag(target)}.level.tsv":
            level_text(track_id, target, densest[track_id], ceiling=run["display_ceiling"], seed=run["display_seed"])
        for track_id in ids for target in run["display_targets"]
    }
    if run.get("skip_display_tracks"):
        # Independent DISPLAY_SKIPPED fixture: only shared source facts, no sampling results.
        levels = {name: "\n".join(line for line in text.splitlines() if line.split("\t", 1)[0] in {
            "track_id", "target", "ceiling", "seed", "source_contig", "source_start", "source_end", "source_count"}
        ) + "\nstatus\tskipped\n" for name, text in levels.items()}
    parsed = load_levels(list(levels.values()), ids, run["display_targets"])
    config = config_from_inputs(inputs, CONTIGS, parsed, analyses)
    files = {
        "reference/assembly.fasta": ">ctg\nACGT\n",
        "reference/assembly.fasta.fai": "ctg\t4\t5\t4\t5\n",
        "contigs.json": json.dumps([[name, length] for name, length in CONTIGS.items()]),
        "versions/v1.yml": '"Q:BWAMEM2_MEM":\n    bwa-mem2: 2.3\n    samtools: 1.22.1\n',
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
    for track_id in ids:
        for suffix, text in ((".bam", "bam"), (".bam.bai", "bai"), (".flagstat.txt", FLAGSTAT)):
            files[f"alignments/{track_id}{suffix}"] = text
        files[f"coverage/{track_id}.bw"] = "bigwig"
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


def test_builds_a_valid_schema_3_bundle(tmp_path):
    out, counts = build(tmp_path)
    manifest = validate_bundle(out)
    assert manifest["schema_version"] == 3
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
    assert manifest["tool_versions"] == {"bwa-mem2": "2.3", "jbrowse": "4.3.0", "mosdepth": "0.3.14", "samtools": "1.22.1"}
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


def test_unannotated_bundle_has_no_annotation_trix_or_jbrowse_version(tmp_path):
    out, _ = build(tmp_path, UNANNOTATED)
    manifest = validate_bundle(out)
    assert manifest["annotation"] is None and manifest["jbrowse"]["cli_version"] == "not used"
    assert not (out / "annotation").exists() and not (out / "trix").exists()
    config = config_of(out)
    assert "aggregateTextSearchAdapters" not in config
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
    assert ANNOTATION_TRACK_ID in RESERVED_TRACK_IDS


def test_rejects_reserved_annotation_track_id(tmp_path):
    tracks = [{**TRACKS[0], "track_id": "annotation"}, TRACKS[1]]
    with pytest.raises(ValidationError, match="reserved"):
        build(tmp_path, {**INPUTS, "tracks": tracks}, densest={"annotation": 3000, "long-reads-ont": 500})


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
    (lambda out: edit_json(out / "manifest.json", lambda m: m.update(schema_version=1)), "schema_version 3"),
    (lambda out: (out / "alignments" / "display" / "reads-one.1k.bam").unlink(), "Missing file"),
    (lambda out: (out / "coverage" / "reads-one.bw").write_text("longer bigwig"), "Size mismatch"),
    (lambda out: edit_tracked(out, "local.template.jbrowse", lambda c: c["tracks"].pop()), "Local template"),
])
def test_validator_detects_tampering(tmp_path, tamper, message):
    out, _ = build(tmp_path)
    tamper(out)
    with pytest.raises(ValidationError, match=message):
        validate_bundle(out)
