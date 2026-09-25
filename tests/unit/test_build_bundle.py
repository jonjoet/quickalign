import json
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

import qa_build_bundle
from qa_bundle import ANNOTATION_TRACK_ID, _localize_config, config_from_inputs, validate_bundle
from qa_common import RESERVED_TRACK_IDS, ValidationError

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
INPUTS = {
    "prefix": "sample_refA",
    "reference": {"id": "refA", "display_name": "ref original.fa", "order": 0},
    "annotation": {"display_name": "genes original.gff3"},
    "tracks": TRACKS,
    "run": {"engine": "nextflow", "pipeline_version": "0.2.0", "nextflow_version": "26.04.6",
            "sort_memory_per_worker": "256M"},
}
UNANNOTATED = {**INPUTS, "prefix": "sample_refC", "annotation": None}
TRIX_ADAPTER = {
    "type": "TrixTextSearchAdapter", "textSearchAdapterId": "assembly-index",
    "ixFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ix"},
    "ixxFilePath": {"locationType": "UriLocation", "uri": "trix/assembly.ixx"},
    "metaFilePath": {"locationType": "UriLocation", "uri": "trix/assembly_meta.json"},
    "assemblyNames": ["assembly"],
}


def fake_text_index(config: dict) -> tuple[dict, dict[str, str]]:
    """Stand-in for JBROWSE_TEXT_INDEX: the indexed config plus the trix/ files it writes."""
    indexed = {**config, "aggregateTextSearchAdapters": [TRIX_ADAPTER]}
    return indexed, {"trix/assembly.ix": "index\n", "trix/assembly.ixx": "offset\n", "trix/assembly_meta.json": "{}\n"}


def stage(tmp_path: Path, inputs=INPUTS, symlinks=False) -> Path:
    """Lay out exactly what JBROWSE_BUNDLE stages under inputs/."""
    real = tmp_path / "real"
    staged = tmp_path / "inputs"
    annotated = inputs["annotation"] is not None
    config = config_from_inputs(inputs, CONTIGS)
    versions = '"Q:BWAMEM2_MEM":\n    bwa-mem2: 2.2.1\n    samtools: 1.22.1\n'
    files = {
        "reference/assembly.fasta": ">ctg\nACGT\n",
        "reference/assembly.fasta.fai": "ctg\t4\t5\t4\t5\n",
        "contigs.json": json.dumps([[name, length] for name, length in CONTIGS.items()]),
    }
    if annotated:
        files["annotation/features.gff3.gz"] = "gff"
        files["annotation/features.gff3.gz.tbi"] = "tbi"
        config, trix = fake_text_index(config)
        files.update(trix)
        files["versions/v2.yml"] = '"Q:JBROWSE_TEXT_INDEX":\n    jbrowse: 4.3.0\n'
    files["config.json"] = json.dumps(config)
    files["versions/v1.yml"] = versions
    for track in inputs["tracks"]:
        for suffix, text in ((".bam", "bam"), (".bam.bai", "bai"), (".flagstat.txt", FLAGSTAT)):
            files[f"alignments/{track['track_id']}{suffix}"] = text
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


def test_manifest_tool_versions_merge_every_staged_file(tmp_path):
    out, _ = build(tmp_path)
    assert validate_bundle(out)["tool_versions"] == {"bwa-mem2": "2.2.1", "jbrowse": "4.3.0", "samtools": "1.22.1"}


def test_config_cli_writes_the_expected_portable_config(tmp_path):
    (tmp_path / "inputs.json").write_text(json.dumps(INPUTS))
    (tmp_path / "contigs.json").write_text(json.dumps([["ctg", 4]]))
    subprocess.run(["python3", str(BIN / "qa_bundle_config.py"), "--inputs", "inputs.json",
                    "--contigs", "contigs.json", "--out", "config.json"], cwd=tmp_path, check=True)
    config = json.loads((tmp_path / "config.json").read_text())
    assert config == config_from_inputs(INPUTS, CONTIGS)
    assert [t["trackId"] for t in config["tracks"]] == ["annotation", "reads-one", "long-reads-ont"]
    assert "aggregateTextSearchAdapters" not in config  # added later by JBROWSE_TEXT_INDEX


def test_builds_valid_bundle_in_samplesheet_order(tmp_path):
    out, counts = build(tmp_path)
    manifest = validate_bundle(out)
    config = json.loads((out / "config.json").read_text())
    assert [t["trackId"] for t in config["tracks"]] == ["annotation", "reads-one", "long-reads-ont"]
    assert config["tracks"][0]["name"] == "genes original.gff3"
    assert config["tracks"][1]["name"] == "reads one (paired)"
    assert config["tracks"][1]["metadata"]["read2"] == "R 2.fastq.gz"
    assert config["tracks"][2]["category"] == ["Alignments", "Nanopore"]
    assert config["aggregateTextSearchAdapters"] == [TRIX_ADAPTER]
    assert config["defaultSession"]["views"][0]["init"] == {
        "assembly": "assembly", "loc": "ctg:1..4",
        "tracks": ["assembly-ReferenceSequenceTrack", "annotation", "reads-one"]}
    assert _localize_config(config) == json.loads((out / "local.template.jbrowse").read_text())
    assert manifest["schema_version"] == 1
    assert manifest["sample_name"] == "sample_refA"
    assert manifest["reference"]["id"] == "refA"
    assert manifest["reference"]["display_name"] == "ref original.fa"
    assert manifest["warnings"] == []
    assert manifest["read_groups"][0]["counts"] == {"mapped": 3, "total": 4}
    assert manifest["read_groups"][0]["input_display_names"] == ["R 1.fastq.gz", "R 2.fastq.gz"]
    assert manifest["read_groups"][1]["preset"] == "minimap2 map-ont"
    assert manifest["tool_versions"]["jbrowse"] == "4.3.0"
    assert manifest["jbrowse"]["cli_version"] == "4.3.0"
    assert manifest["tool_versions"]["bwa-mem2"] == "2.2.1"
    assert manifest["application"] == {"name": "quickalign", "version": "0.2.0", "engine": "nextflow"}
    assert "the reference, annotation and first BAM" in (out / "README.txt").read_text()
    assert counts["read_groups"][1] == {"track_id": "long-reads-ont", "label": "Long reads, ONT",
                                        "technology": "nanopore", "layout": "single", "order": 1,
                                        "mapped": 3, "total": 4}
    assert counts["bundle"] == "sample_refA.jbrowse" and counts["reference_order"] == 0
    serialized = b"".join(p.read_bytes() for p in out.rglob("*") if p.is_file())
    assert str(tmp_path).encode() not in serialized


def test_unannotated_bundle_is_schema_2_without_annotation_or_trix(tmp_path):
    out, _ = build(tmp_path, UNANNOTATED)
    manifest = validate_bundle(out)
    assert manifest["schema_version"] == 2 and manifest["annotation"] is None
    assert manifest["jbrowse"]["cli_version"] == "not used"
    assert not (out / "annotation").exists() and not (out / "trix").exists()
    config = json.loads((out / "config.json").read_text())
    assert [t["trackId"] for t in config["tracks"]] == ["reads-one", "long-reads-ont"]
    assert "aggregateTextSearchAdapters" not in config
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == ["assembly-ReferenceSequenceTrack", "reads-one"]
    readme = (out / "README.txt").read_text()
    assert "the reference and first BAM" in readme and "annotation" not in readme
    assert _localize_config(config) == json.loads((out / "local.template.jbrowse").read_text())


def test_staged_symlinks_become_regular_files(tmp_path):
    out, _ = build(tmp_path, symlinks=True)
    assert not any(p.is_symlink() for p in out.rglob("*"))
    validate_bundle(out)


def test_resolvers_are_byte_copies_and_shell_resolver_is_executable(tmp_path):
    out, _ = build(tmp_path)
    for name in RESOLVERS:
        assert (out / name).read_bytes() == (ASSETS / name).read_bytes()
    assert (out / "resolve-local.sh").stat().st_mode & stat.S_IXUSR
    assert b"\r\n" in (out / "resolve-local.cmd").read_bytes()


def test_shell_resolver_survives_relocation(tmp_path):
    out, _ = build(tmp_path)
    moved = tmp_path / "moved $'\"&[](); unicode-é" / "renamed sample.jbrowse"
    moved.parent.mkdir()
    out.rename(moved)
    stdout = subprocess.run(["/bin/bash", str(moved / "resolve-local.sh")], check=True,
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
    assert paths and all(p.is_file() and p.is_relative_to(moved) for p in paths)
    assert validate_bundle(moved)["sample_name"] == "sample_refA"


def test_rejects_unsorted_tracks(tmp_path):
    staged = stage(tmp_path)
    shuffled = {**INPUTS, "tracks": list(reversed(TRACKS))}
    with pytest.raises(ValidationError, match="sorted by samplesheet order"):
        qa_build_bundle.build(shuffled, staged, tmp_path / "x.jbrowse")


def test_label_annotation_gets_a_distinct_track_id_and_validates(tmp_path):
    tracks = [{**TRACKS[0], "track_id": "annotation-2", "label": "Annotation", "order": 0},
              {**TRACKS[1], "track_id": "annotation-2-2", "label": "Annotation-2", "order": 1}]
    out, _ = build(tmp_path, {**INPUTS, "tracks": tracks})
    manifest = validate_bundle(out)
    config = json.loads((out / "config.json").read_text())
    assert [t["trackId"] for t in config["tracks"]] == ["annotation", "annotation-2", "annotation-2-2"]
    assert [g["label"] for g in manifest["read_groups"]] == ["Annotation", "Annotation-2"]


def test_reserved_ids_match_the_bundle_contract():
    # qa_common (Task 2) reserves the ID; qa_bundle (Task 7) owns the annotation track that needs it.
    assert RESERVED_TRACK_IDS == {ANNOTATION_TRACK_ID}


def test_rejects_reserved_annotation_track_id(tmp_path):
    staged = stage(tmp_path)
    reserved = {**INPUTS, "tracks": [{**TRACKS[0], "track_id": "annotation"}]}
    with pytest.raises(ValidationError, match="reserved for the annotation track"):
        qa_build_bundle.build(reserved, staged, tmp_path / "x.jbrowse")


def test_rejects_staged_bam_mismatch(tmp_path):
    staged = stage(tmp_path)
    (staged / "alignments" / "stray.bam").write_bytes(b"bam")
    with pytest.raises(ValidationError, match="do not match tracks"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "x.jbrowse")


def test_rejects_existing_outdir(tmp_path):
    staged = stage(tmp_path)
    (tmp_path / "x.jbrowse").mkdir()
    with pytest.raises(ValidationError, match="already exists"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "x.jbrowse")


def test_annotation_and_trix_must_agree_with_inputs(tmp_path):
    staged = stage(tmp_path / "a")                      # annotated staging, unannotated inputs
    with pytest.raises(ValidationError, match="annotation files were staged"):
        qa_build_bundle.build(UNANNOTATED, staged, tmp_path / "a.jbrowse")
    staged = stage(tmp_path / "b")
    shutil.rmtree(staged / "trix")                      # text index missing for an annotated bundle
    with pytest.raises(ValidationError, match="Trix index"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "b.jbrowse")


def test_rejects_staged_config_that_does_not_match_inputs(tmp_path):
    staged = stage(tmp_path)
    config = json.loads((staged / "config.json").read_text())
    config["tracks"][1]["name"] = "tampered"
    (staged / "config.json").write_text(json.dumps(config))
    with pytest.raises(ValidationError, match="does not match these bundle inputs"):
        qa_build_bundle.build(INPUTS, staged, tmp_path / "x.jbrowse")


def test_validator_detects_tampering(tmp_path):
    out, _ = build(tmp_path)
    (out / "annotation" / "features.gff3.gz").write_bytes(b"changed")
    with pytest.raises(ValidationError, match="(Size|SHA-256) mismatch"):
        validate_bundle(out)


def _rewrite_json(bundle: Path, name: str, value) -> None:
    """Replace a JSON file and refresh its manifest inventory record."""
    import hashlib
    payload = (json.dumps(value, indent=2, sort_keys=True) + "\n").encode()
    (bundle / name).write_bytes(payload)
    manifest = json.loads((bundle / "manifest.json").read_text())
    for record in manifest["files"]:
        if record["path"] == name:
            record.update(size=len(payload), sha256=hashlib.sha256(payload).hexdigest())
    (bundle / "manifest.json").write_text(json.dumps(manifest))


def test_schema_2_validator_rejects_annotation_remnants(tmp_path):
    out, _ = build(tmp_path, UNANNOTATED)
    config = json.loads((out / "config.json").read_text())
    config["tracks"].insert(0, {"type": "FeatureTrack", "trackId": "annotation", "adapter": {"type": "Gff3TabixAdapter"}})
    _rewrite_json(out, "config.json", config)
    with pytest.raises(ValidationError, match="only BAM tracks"):
        validate_bundle(out)
