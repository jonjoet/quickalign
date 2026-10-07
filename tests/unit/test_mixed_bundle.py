"""Independent producer-folder fixtures for the frozen bundle exchange contract.

These opaque tiny payloads test packaging, provenance and config safety, not biological/tool validity.
Actual VCF/tabix/BigWig rendering belongs to the producer and integrated runtime gates.
"""
import copy
import gzip
import hashlib
import json
import shutil
import subprocess
import zipfile
from pathlib import Path

import pytest

import qa_build_bundle
import qa_bundle_config
import qa_zip_bundle
from qa_bundle import (OVERLAY_TRACK_ID, _config_uris, _localize_config, config_from_inputs, levels_from_dir,
                       products_from_dirs, tracks_from_manifest, validate_bundle)
from qa_common import ValidationError
from test_build_bundle import (CONTIGS, DENSEST, INPUTS, RUN, TRIX_ADAPTER, config_of, edit_json, edit_tracked, stage)

# Deliberately copied from the approved exchange schema, not producer source or bundle constants.
CALLER_POLICY = {
    "min_mapping_quality": 20, "min_base_quality": 20, "exclude_flags": 1796,
    "use_best_n_alleles": 0, "haplotype_length": 3, "min_depth": 20, "min_alt_count": 5,
    "min_alt_strand": 0, "mode": "pooled-continuous", "min_alt_fraction": "0.05", "coverage_limit": None,
    "overlap_policy": "freebayes_native", "read_group_policy": "track_id",
}
COMPOSITION_POLICY = {
    "min_mapping_quality": 20, "min_base_quality": 20, "exclude_flags": 1796, "max_depth_argument": 0,
    "baq": False, "count_orphans": True, "reverse_del": True,
    "overlap_policy": "htslib_1.22.1_proper_pair_adjustment", "positions": "all_reference_positions",
    "fraction_denominator": "acgt_depth",
}
TOOLS = {
    "freebayes": {"name": "freebayes", "version": "1.3.10", "image": "quay.io/biocontainers/freebayes:1.3.10--h3752d28_1@sha256:212b2e7182fec427e0d6956ac8e9636e87de9a19c92cb7a20326a9ce8f99a9c6"},
    "samtools": {"name": "samtools", "version": "1.22.1", "image": "quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2"},
    "bgzip": {"name": "bgzip", "version": "1.22.1", "image": "quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293"},
    "tabix": {"name": "tabix", "version": "1.22.1", "image": "quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293"},
    "gzip": {"name": "gzip", "version": "BusyBox 1.36.1", "image": "quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2"},
    "bedGraphToBigWig": {"name": "bedGraphToBigWig", "version": "482", "image": "quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a"},
    "ucsc-bedgraphtobigwig": {"name": "ucsc-bedgraphtobigwig", "version": "482", "image": "quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a"},
    "python": {"name": "python", "version": "3.12.12", "image": "localhost/quickalign-utils:0.1.0"},
}


def inputs_for(mixed=True, skip=False, annotated=True):
    inputs = copy.deepcopy(INPUTS)
    if not annotated:
        inputs["annotation"] = None
    if mixed or skip:
        inputs["mixed_population"] = {"enabled": mixed}
        inputs["run"]["skip_display_tracks"] = skip
    return inputs


def fixture_product(root, inputs, track, kind, *, empty=False):
    directory = root / kind / f'{track["track_id"]}.{kind}'
    directory.mkdir(parents=True)
    vcf_header = ('##fileformat=VCFv4.2\n##fileDate=20261007\n'
                  '##commandline=freebayes --pooled-continuous input/filtered.bam\n'
                  '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + track["track_id"] + '\n')
    native = vcf_header + ('' if empty else 'ctg\t2\t.\tC\tT\t7\t.\tSAF=3;SAR=2\tDP:RO:AO\t20:15:5\n')
    if kind == "caller":
        payloads = {"native.vcf": native.encode(), "native.stderr.log": b"fixture stderr\n",
                    "alleles.tsv.gz": gzip.compress(b"contig\tpos\tref\talt\n", mtime=0),
                    "accepted.vcf.gz": gzip.compress(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", mtime=0),
                    "accepted.vcf.gz.tbi": b"fixture TBI\0"}
        counts = {"native_records": 0 if empty else 1, "native_alts": 0 if empty else 1,
                  "accepted_alts": 0 if empty else 1}
        policy = CALLER_POLICY
        tool_names = ["bgzip", "freebayes", "python", "samtools", "tabix"]
        commands = [
            {"stage": "SAMTOOLS_CALLING_INPUT", "argv": ["samtools", "view", "--no-PG", "-b", "-F", "1796", "-q", "20", "-o", "filtered.tmp.bam", "input/reads.bam"]},
            {"stage": "FREEBAYES_CALL", "argv": ["freebayes", "--fasta-reference", "input/assembly.fasta", "--pooled-continuous", "--use-best-n-alleles", "0", "--haplotype-length", "3", "--min-mapping-quality", "20", "--min-base-quality", "20", "--min-coverage", "20", "--min-alternate-count", "5", "--min-alternate-fraction", "0.05", "input/filtered.bam"]},
            {"stage": "FREEBAYES_SUMMARY", "argv": ["qa_freebayes.py", "summary", "--vcf", "native.vcf"]},
            {"stage": "HTSLIB_CALLED_VARIANTS", "argv": ["tabix", "-p", "vcf", "accepted.vcf.gz"]},
            {"stage": "FREEBAYES_PRODUCTS", "argv": ["qa_freebayes.py", "products", "--out", f'{track["track_id"]}.caller']},
        ]
        status = "no_accepted_variants" if empty else "complete"
    else:
        payloads = {"counts.tsv.gz": gzip.compress(b"#contig\tpos\tref\tpileup_depth\tacgt_depth\nctg\t1\tA\t0\t0\n", mtime=0),
                    "counts.tsv.gz.tbi": b"fixture TBI\0", "depth.bw": b"fixture depth BW\0"}
        if not empty:
            payloads.update({f"{base}.bw": f"fixture {base} BW\0".encode() for base in "ACGT"})
        counts = {"reference_positions": 4, "acgt_positions": 0 if empty else 1,
                  "pileup_observations": 0 if empty else 20, "acgt_observations": 0 if empty else 20}
        policy = COMPOSITION_POLICY
        tool_names = ["bgzip", "gzip", "python", "samtools", "tabix", "ucsc-bedgraphtobigwig"]
        commands = [
            {"stage": "SAMTOOLS_COMPOSITION_PILEUP", "argv": ["samtools", "mpileup", "-aa", "-A", "-B", "-d", "0", "-q", "20", "-Q", "20", "--ff", "1796", "--reverse-del", "-f", "input/assembly.fasta", "input/reads.bam"]},
            {"stage": "COMPOSITION_SUMMARY", "argv": ["qa_composition.py", "summary", "--pileup", "full.pileup.gz"]},
            {"stage": "HTSLIB_COMPOSITION_COUNTS", "argv": ["tabix", "-s", "1", "-b", "2", "-e", "2", "counts.tsv.gz"]},
            {"stage": "UCSC_COMPOSITION_BIGWIG", "argv": ["bedGraphToBigWig", "depth.bedgraph", "chrom.sizes", "depth.bw"]},
            {"stage": "COMPOSITION_PRODUCTS", "argv": ["qa_composition.py", "products", "--out", f'{track["track_id"]}.composition']},
        ]
        status = "complete"
    for name, data in payloads.items():
        (directory / name).write_bytes(data)
    metadata = {"schema": "quickalign-mixed-product", "schema_version": 1, "kind": kind,
                "reference_id": inputs["reference"]["id"], "track_id": track["track_id"],
                "technology": track["technology"], "layout": track["layout"], "source": "canonical_full_bam",
                "policy": copy.deepcopy(policy), "tools": [copy.deepcopy(TOOLS[name]) for name in tool_names],
                "commands": commands, "counts": counts, "status": status,
                "files": [{"path": name, "size": len(data), "sha256": hashlib.sha256(data).hexdigest()}
                          for name, data in sorted(payloads.items())]}
    if kind == "composition":
        metadata["fraction_status"] = "no_usable_bases" if empty else "available"
    (directory / "analysis.json").write_text(json.dumps(metadata, indent=1) + "\n")
    return directory


def mixed_stage(tmp_path, inputs=None, *, empty=False, densest=DENSEST):
    inputs = inputs or inputs_for()
    mixed_root = tmp_path / "inputs/mixed"
    enabled = inputs.get("mixed_population", {}).get("enabled", False)
    if enabled:
        for track in inputs["tracks"]:
            for kind in ("caller", "composition"):
                fixture_product(mixed_root, inputs, track, kind, empty=empty)
    analyses = products_from_dirs(inputs, CONTIGS, mixed_root / "caller", mixed_root / "composition")
    return stage(tmp_path, inputs, densest=densest, analyses=analyses)


def mixed_build(tmp_path, inputs=None, **kwargs):
    inputs = inputs or inputs_for()
    staged = mixed_stage(tmp_path, inputs, **kwargs)
    out = tmp_path / f'{inputs["prefix"]}.jbrowse'
    qa_build_bundle.build(inputs, staged, out)
    return out, staged


@pytest.mark.parametrize("mixed,skip", [(False, False), (True, False), (False, True), (True, True)])
@pytest.mark.parametrize("annotated", [False, True])
def test_four_state_matrix_and_complete_source_links(tmp_path, mixed, skip, annotated):
    inputs = inputs_for(mixed, skip, annotated)
    out, staged = mixed_build(tmp_path, inputs)
    manifest = validate_bundle(out)
    assert manifest["schema_version"] == (4 if mixed or skip else 3)
    assert ("mixed_population" in manifest) == (mixed or skip)
    assert ("skip_display_tracks" in manifest["display_policy"]) == (mixed or skip)
    if mixed or skip:
        assert manifest["mixed_population"] == {"enabled": mixed}
        assert manifest["display_policy"]["skip_display_tracks"] is skip
    inventory = {r["path"]: r for r in manifest["files"]}
    by_id = {t["trackId"]: t for t in config_of(out)["tracks"]}
    for group in manifest["read_groups"]:
        tid = group["track_id"]
        assert ("mixed_population" in group) == mixed
        assert group["full"]["densest_window"]["count"] == DENSEST[tid]
        assert (out / f"alignments/{tid}.bam").read_bytes() == (staged / f"alignments/{tid}.bam").read_bytes()
        if skip:
            assert [r["status"] for r in group["display_levels"]] == ["skipped", "skipped"]
            assert all(set(r) == {"target", "tag", "status"} for r in group["display_levels"])
            assert group["default_track_id"] == tid
        if mixed:
            block = group["mixed_population"]
            assert block["source"] == {"bam": {"path": f"alignments/{tid}.bam", "sha256": inventory[f"alignments/{tid}.bam"]["sha256"]},
                                       "reference": {"path": "reference/assembly.fasta", "sha256": inventory["reference/assembly.fasta"]["sha256"]}}
            for kind in ("caller", "composition"):
                source = staged / "mixed" / kind / f"{tid}.{kind}"
                destination = out / "mixed" / tid / kind
                assert {p.name for p in destination.iterdir()} == {p.name for p in source.iterdir()}
                assert all((destination / p.name).read_bytes() == p.read_bytes() for p in source.iterdir())
            assert by_id[f"{tid}:variants"]["adapter"]["type"] == "VcfTabixAdapter"
            assert by_id[f"{tid}:variants"]["displays"] == [{
                "type": "LinearVariantDisplay", "displayId": f"{tid}:variants-LinearVariantDisplay",
                "renderer": {"type": "CanvasFeatureRenderer", "showLabels": True, "showDescriptions": True,
                             "displayMode": "normal", "labels": {
                                 "name": "jexl:get(feature,'REF') + '→' + get(feature,'ALT')[0] + ' · ALT ' + round(get(feature,'INFO').QA_AF[0] * 1000) / 10 + '%'",
                                 "description": "jexl:'AO/DP ' + get(feature,'INFO').QA_AO[0] + '/' + get(feature,'INFO').QA_DP[0]",
                                 "nameColor": "#222222", "descriptionColor": "#555555"}}}]
            assert by_id[f"{tid}:composition-depth"]["adapter"]["bigWigLocation"]["uri"] == f"mixed/{tid}/composition/depth.bw"
            fractions = by_id[f"{tid}:composition"]
            assert [s["name"] for s in fractions["adapter"]["subadapters"]] == list("ACGT")
            assert fractions["displays"] == [{"type": "MultiLinearWiggleDisplay", "displayId": f"{tid}:composition-MultiLinearWiggleDisplay",
                                               "defaultRendering": "multiline", "minScore": 0, "maxScore": 1, "scaleType": "linear"}]
            assert fractions["category"] == ["Mixed population", group["technology"].title(), group["label"]]
    assert any(":variants" in tid for tid in by_id) == mixed
    visible = config_of(out)["defaultSession"]["views"][0]["init"]["tracks"]
    assert visible[-1] == ("reads-one" if skip else "reads-one:display-1k")
    assert not any(":composition" in tid or ":variants" in tid for tid in visible)
    assert any("display/" in name for name in inventory) != skip
    assert "Sampled display tracks were disabled" in (out / "README.txt").read_text() if skip else True


@pytest.mark.parametrize("mixed", [False, True])
@pytest.mark.parametrize("dense", [False, True])
def test_skipped_readme_agrees_with_initial_session(tmp_path, mixed, dense):
    inputs = inputs_for(mixed, True)
    inputs["run"].update(display_targets=[1000], display_ceiling=2000)
    out, _ = mixed_build(tmp_path, inputs, densest={"reads-one": 3000 if dense else 500, "long-reads-ont": 500})
    visible = config_of(out)["defaultSession"]["views"][0]["init"]["tracks"]
    assert ("reads-one" in visible) != dense
    assert "reads-one" in {t["trackId"] for t in config_of(out)["tracks"]}
    assert "coverage only" in (out / "README.txt").read_text() if dense else "full alignment" in (out / "README.txt").read_text()
    text = (out / "README.txt").read_text()
    assert "use the display" not in text and "display ~" not in text
    assert "Sampled display tracks were disabled" in text
    first = next(t for t in config_of(out)["tracks"] if t["trackId"] == "reads-one")
    if dense:
        assert first["name"].endswith("dense regions will not render; sampled display tracks disabled; use coverage")
    assert tracks_from_manifest(validate_bundle(out))[0].default_track_id == "reads-one"


@pytest.mark.parametrize("skip", [False, True])
def test_header_only_and_no_usable_bases_preserve_depth_and_downloads(tmp_path, skip):
    out, _ = mixed_build(tmp_path, inputs_for(True, skip), empty=True)
    manifest = validate_bundle(out)
    for group in manifest["read_groups"]:
        block = group["mixed_population"]
        assert block["caller"]["metadata"]["status"] == "no_accepted_variants"
        assert block["composition"]["metadata"]["fraction_status"] == "no_usable_bases"
        assert block["tracks"]["composition"] is None
        assert not (out / block["composition"]["directory"] / "A.bw").exists()
    ids = {t["trackId"] for t in config_of(out)["tracks"]}
    assert "reads-one:variants" in ids and "reads-one:composition-depth" in ids and "reads-one:composition" not in ids
    text = (out / "README.txt").read_text()
    for phrase in ("Filtered alternate-observation fraction (AO/DP); not a genotype frequency or clone abundance.",
                   "No usable A/C/G/T observations means missing composition, not reference-only.",
                   "No accepted variants means none passed these calling rules; it does not mean no alternative observations were present.",
                   "gzip -dc counts.tsv.gz", "tabix -R", "below the caller", "Complex REF/ALT"):
        assert phrase in text


def test_mixed_config_cli_and_nested_locations_relocate(tmp_path):
    inputs = inputs_for()
    out, staged = mixed_build(tmp_path, inputs)
    path = tmp_path / "bundle-inputs.json"
    path.write_text(json.dumps(inputs))
    target = tmp_path / "generated-config.json"
    assert qa_bundle_config.main(["--inputs", str(path), "--contigs", str(staged / "contigs.json"),
                                 "--levels", str(staged / "levels"), "--caller-products", str(staged / "mixed/caller"),
                                 "--composition-products", str(staged / "mixed/composition"), "--out", str(target)]) == 0
    expected = config_of(out)
    del expected["aggregateTextSearchAdapters"]
    assert json.loads(target.read_text()) == expected
    moved = tmp_path / "moved $'\"& space" / "portable.jbrowse"
    shutil.copytree(out, moved)
    result = subprocess.run(["bash", str(moved / "resolve-local.sh")], check=True, capture_output=True, text=True)
    local = json.loads(Path(result.stdout.strip().splitlines()[-1]).read_text())
    uris = list(_config_uris(config_of(out)))
    locations = []
    def visit(value):
        if isinstance(value, dict):
            if "localPath" in value:
                locations.append(value["localPath"])
            for child in value.values():
                visit(child)
        elif isinstance(value, list):
            for child in value:
                visit(child)
    visit(local)
    assert len(locations) == len(uris)
    assert all(Path(path).is_file() and str(moved) in path for path in locations)
    assert len([uri for uri in uris if uri.startswith("mixed/")]) == 14
    assert json.loads((out / "local.template.jbrowse").read_text()) == _localize_config(config_of(out))


def test_zip_includes_all_native_derived_metadata_when_intermediates_disabled(tmp_path):
    inputs = inputs_for()
    inputs["run"]["save_intermediates"] = False
    out, staged = mixed_build(tmp_path, inputs)
    archive = tmp_path / "bundle.zip"
    qa_zip_bundle.zip_bundle(out, archive)
    with zipfile.ZipFile(archive) as zipped:
        expected = {out.name + "/" + p.relative_to(out).as_posix() for p in (out / "mixed").rglob("*") if p.is_file()}
        assert expected <= set(zipped.namelist())
        for name in expected:
            assert zipped.read(name) == (out.parent / name).read_bytes()
        assert zipped.read(out.name + "/mixed/reads-one/caller/native.vcf") == (staged / "mixed/caller/reads-one.caller/native.vcf").read_bytes()


@pytest.mark.parametrize("kind", ["caller", "composition"])
@pytest.mark.parametrize("damage", ["absent", "extra_assignment", "cross_reference", "cross_track", "index", "extra_file", "symlink", "bad_hash", "bad_size", "duplicate_file", "path_traversal", "absolute_path"])
def test_rejects_malformed_or_cross_assignment_staged_products(tmp_path, kind, damage):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    directory = staged / "mixed" / kind / f"reads-one.{kind}"
    metadata = directory / "analysis.json"
    index = "accepted.vcf.gz.tbi" if kind == "caller" else "counts.tsv.gz.tbi"
    if damage == "absent":
        shutil.rmtree(directory)
    elif damage == "extra_assignment":
        shutil.copytree(directory, staged / "mixed" / kind / f"foreign.{kind}")
    elif damage in ("cross_reference", "cross_track"):
        edit_json(metadata, lambda m: m.update(**{"reference_id" if damage == "cross_reference" else "track_id": "foreign"}))
    elif damage == "index":
        (directory / index).unlink()
    elif damage == "extra_file":
        (directory / "full.pileup.gz").write_bytes(b"unexpected work evidence")
    elif damage == "symlink":
        target = tmp_path / "outside-index"
        (directory / index).rename(target)
        (directory / index).symlink_to(target)
    elif damage == "bad_hash":
        edit_json(metadata, lambda m: m["files"][0].update(sha256="0" * 64))
    elif damage == "bad_size":
        edit_json(metadata, lambda m: m["files"][0].update(size=999))
    elif damage == "duplicate_file":
        edit_json(metadata, lambda m: m["files"].append(m["files"][0]))
    elif damage == "path_traversal":
        edit_json(metadata, lambda m: m["files"][0].update(path="../outside"))
    elif damage == "absolute_path":
        edit_json(metadata, lambda m: m["files"][0].update(path="/outside"))
    with pytest.raises(ValidationError):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")
    assert not (tmp_path / "out.jbrowse").exists()


@pytest.mark.parametrize("kind", ["caller", "composition"])
@pytest.mark.parametrize("damage", ["extra_top", "missing_top", "schema", "schema_bool", "source", "count_bool", "count_float", "count_negative", "status", "policy_extra", "policy_missing", "mq_bool", "mq_string", "bq_zero", "flag_mask", "overlap_alias", "tool_image", "tool_version", "tool_order", "tool_extra", "tool_missing", "command_absolute", "command_missing_argv", "command_order", "command_stage_missing", "files_order"])
def test_exact_metadata_shapes_and_policies_rejected(tmp_path, kind, damage):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed" / kind / f"reads-one.{kind}" / "analysis.json"
    def change(m):
        if damage == "extra_top":
            m["chemistry"] = "invented"
        elif damage == "missing_top":
            m.pop("tools")
        elif damage == "schema":
            m["schema_version"] = 2
        elif damage == "schema_bool":
            m["schema_version"] = True
        elif damage == "source":
            m["source"] = "sampled_display_bam"
        elif damage.startswith("count_"):
            key = "native_records" if kind == "caller" else "acgt_positions"
            m["counts"][key] = {"count_bool": True, "count_float": 1.0, "count_negative": -1}[damage]
        elif damage == "status":
            m["status"] = "failed"
        elif damage == "policy_extra":
            m["policy"]["display_seed"] = 42
        elif damage == "policy_missing":
            m["policy"].pop("exclude_flags")
        elif damage == "mq_bool":
            m["policy"]["min_mapping_quality"] = True
        elif damage == "mq_string":
            m["policy"]["min_mapping_quality"] = "20"
        elif damage == "bq_zero":
            m["policy"]["min_base_quality"] = 0
        elif damage == "flag_mask":
            m["policy"]["exclude_flags"] = 3844
        elif damage == "overlap_alias":
            m["policy"]["overlap_removal"] = m["policy"].pop("overlap_policy")
        elif damage == "tool_image":
            m["tools"][0]["image"] = "unpinned:latest"
        elif damage == "tool_version":
            m["tools"][0]["version"] = "0.0.0"
        elif damage == "tool_order":
            m["tools"].reverse()
        elif damage == "tool_extra":
            m["tools"].append(m["tools"][0])
        elif damage == "tool_missing":
            m["tools"] = [tool for tool in m["tools"] if tool["name"] != "python"]
        elif damage == "command_absolute":
            m["commands"][0]["argv"].append("/home/private/input.bam")
        elif damage == "command_missing_argv":
            m["commands"][0].pop("argv")
        elif damage == "command_order":
            m["commands"].reverse()
        elif damage == "command_stage_missing":
            m["commands"].pop()
        elif damage == "files_order":
            m["files"].reverse()
    edit_json(path, change)
    with pytest.raises(ValidationError):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("fraction", ["0.0500", ".05", "5e-2", "1.0", "0", "NaN", "1e-13", "0.0000000000001", "0.05\n", 0.05, True])
def test_only_canonical_fraction_strings_accepted_at_exchange(tmp_path, fraction):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed/caller/reads-one.caller/analysis.json"
    edit_json(path, lambda m: m["policy"].update(min_alt_fraction=fraction))
    with pytest.raises(ValidationError, match="canonical decimal"):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("fraction", ["0.05", "1", "0.00001", "0.000000000001"])
def test_canonical_fraction_boundaries_preserved(tmp_path, fraction):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed/caller/reads-one.caller/analysis.json"
    edit_json(path, lambda m: m["policy"].update(min_alt_fraction=fraction))
    # Metadata change leaves track configuration intact; provenance retains the exact canonical value.
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    assert validate_bundle(out)["read_groups"][0]["mixed_population"]["caller"]["metadata"]["policy"]["min_alt_fraction"] == fraction


@pytest.mark.parametrize("damage", ["status_available_no_files", "status_empty_with_files", "partial_fraction", "caller_status", "caller_counts", "position_total", "acgt_gt_pileup", "acgt_zero_with_positions", "observations_lt_positions"])
def test_product_status_counts_and_fraction_file_sets_must_agree(tmp_path, damage):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    kind = "caller" if damage.startswith("caller_") else "composition"
    directory = staged / "mixed" / kind / f"reads-one.{kind}"
    path = directory / "analysis.json"
    def change(m):
        if damage == "status_available_no_files":
            m["files"] = [r for r in m["files"] if r["path"] not in ("A.bw", "C.bw", "G.bw", "T.bw")]
        elif damage == "status_empty_with_files":
            m["fraction_status"] = "no_usable_bases"
            m["counts"].update(acgt_positions=0, acgt_observations=0)
        elif damage == "partial_fraction":
            m["files"] = [r for r in m["files"] if r["path"] != "C.bw"]
        elif damage == "caller_status":
            m["status"] = "no_accepted_variants"
        elif damage == "caller_counts":
            m["counts"]["accepted_alts"] = 2
        elif damage == "position_total":
            m["counts"]["reference_positions"] = 5
        elif damage == "acgt_gt_pileup":
            m["counts"]["acgt_observations"] = 21
        elif damage == "acgt_zero_with_positions":
            m["counts"]["acgt_observations"] = 0
        elif damage == "observations_lt_positions":
            m["counts"].update(acgt_positions=4, acgt_observations=3)
    edit_json(path, change)
    with pytest.raises(ValidationError):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("mixed", [False, True])
@pytest.mark.parametrize("damage", ["non_skipped", "missing_level", "policy_seed", "policy_ceiling", "source_disagreement", "display_file"])
def test_skip_levels_are_complete_and_have_exact_policy_without_staged_displays(tmp_path, mixed, damage):
    inputs = inputs_for(mixed, True)
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "levels/reads-one.1k.level.tsv"
    text = path.read_text()
    if damage == "non_skipped":
        # The non-skipped low-depth group is otherwise a valid not_needed level.
        path = staged / "levels/long-reads-ont.1k.level.tsv"
        path.write_text(path.read_text().replace("skipped", "not_needed"))
    elif damage == "missing_level":
        path.unlink()
    elif damage == "policy_seed":
        path.write_text(text.replace("seed\t42", "seed\t43"))
    elif damage == "policy_ceiling":
        path.write_text(text.replace("ceiling\t2500000", "ceiling\t2500001"))
    elif damage == "source_disagreement":
        path.write_text(text.replace("source_count\t3000", "source_count\t3001"))
    elif damage == "display_file":
        (staged / "display").mkdir()
        (staged / "display/reads-one.1k.bam").write_bytes(b"stale")
    with pytest.raises(ValidationError):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("skip", [False, True])
def test_disabled_mixed_rejects_leftover_products(tmp_path, skip):
    inputs = inputs_for(False, skip)
    staged = mixed_stage(tmp_path, inputs)
    for kind in ("caller", "composition"):
        fixture_product(staged / "mixed", inputs, inputs["tracks"][0], kind)
    with pytest.raises(ValidationError, match="product directories"):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


def test_schema3_rejects_skipped_levels(tmp_path):
    staged = mixed_stage(tmp_path, inputs_for(False, True))
    with pytest.raises(ValidationError, match="skip_display_tracks"):
        qa_build_bundle.build(inputs_for(False, False), staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("change", [
    lambda i: i.update(mixed_population={"enabled": False}),
    lambda i: i["run"].update(skip_display_tracks=False),
    lambda i: (i.update(mixed_population={"enabled": False}), i["run"].update(skip_display_tracks=False)),
    lambda i: (i.update(mixed_population={"enabled": "true"}), i["run"].update(skip_display_tracks=False)),
    lambda i: (i.update(mixed_population={"enabled": True, "caller": "menu"}), i["run"].update(skip_display_tracks=False)),
])
def test_rejects_noncanonical_input_state_fields(tmp_path, change):
    inputs = inputs_for(False, False)
    change(inputs)
    with pytest.raises(ValidationError):
        mixed_stage(tmp_path, inputs)


@pytest.mark.parametrize("damage", ["source_hash", "source_path", "directory_path", "metadata_path", "metadata_extra", "metadata_copy", "track_ids", "inventory_hash", "stray_product", "symlink", "missing_index", "group_missing", "extra_block", "schema3", "both_false", "skip_mismatch", "config_nested_path", "config_track_type", "config_scale", "config_autoload", "config_labels"])
def test_schema4_validator_reconstructs_exact_metadata_paths_tracks_and_state(tmp_path, damage):
    out, _ = mixed_build(tmp_path)
    path = out / "manifest.json"
    def change(m):
        block = m["read_groups"][0]["mixed_population"]
        if damage == "source_hash":
            block["source"]["bam"]["sha256"] = "0" * 64
        elif damage == "source_path":
            block["source"]["bam"]["path"] = "alignments/long-reads-ont.bam"
        elif damage == "directory_path":
            block["caller"]["directory"] = "mixed/../outside"
        elif damage == "metadata_path":
            block["caller"]["metadata_file"] = "/outside/analysis.json"
        elif damage == "metadata_extra":
            block["caller"]["metadata"]["extra"] = "surprise"
        elif damage == "track_ids":
            block["tracks"]["composition"] = None
        elif damage == "inventory_hash":
            next(r for r in m["files"] if r["path"] == "mixed/reads-one/caller/native.vcf")["sha256"] = "0" * 64
        elif damage == "group_missing":
            m["read_groups"][0].pop("mixed_population")
        elif damage == "extra_block":
            block["invented"] = {}
        elif damage == "schema3":
            m["schema_version"] = 3
        elif damage == "both_false":
            m["mixed_population"]["enabled"] = False
        elif damage == "skip_mismatch":
            m["display_policy"]["skip_display_tracks"] = True
    if damage == "metadata_copy":
        edit_tracked(out, "mixed/reads-one/caller/analysis.json", lambda m: m["policy"].update(min_depth=21))
    elif damage == "stray_product":
        (out / "mixed/reads-one/caller/filtered.bam").write_bytes(b"stale")
    elif damage == "symlink":
        file = out / "mixed/reads-one/caller/accepted.vcf.gz.tbi"
        file.unlink()
        file.symlink_to(out / "alignments/reads-one.bam.bai")
    elif damage == "missing_index":
        (out / "mixed/reads-one/caller/accepted.vcf.gz.tbi").unlink()
    elif damage.startswith("config_"):
        def alter(c):
            variants = next(t for t in c["tracks"] if t["trackId"] == "reads-one:variants")
            fractions = next(t for t in c["tracks"] if t["trackId"] == "reads-one:composition")
            if damage == "config_nested_path":
                fractions["adapter"]["subadapters"][0]["bigWigLocation"]["uri"] = "mixed/reads-one/composition/C.bw"
            elif damage == "config_track_type":
                variants["adapter"]["type"] = "BamAdapter"
            elif damage == "config_scale":
                fractions["displays"][0]["maxScore"] = 100
            elif damage == "config_labels":
                variants["displays"][0]["renderer"]["labels"]["name"] = "jexl:get(feature,'name')"
            elif damage == "config_autoload":
                c["defaultSession"]["views"][0]["init"]["tracks"].append("reads-one:variants")
        edit_tracked(out, "config.json", alter)
    else:
        edit_json(path, change)
    with pytest.raises(ValidationError):
        validate_bundle(out)


def test_metadata_hashes_are_creation_provenance_not_payload_rehashing(tmp_path):
    out, _ = mixed_build(tmp_path)
    path = out / "mixed/reads-one/caller/native.vcf"
    # Preserve the established size/hash-syntax validation contract for ordinary bundle validation.
    path.write_bytes(b"X" * path.stat().st_size)
    validate_bundle(out)


def test_nextflow_staged_directory_symlinks_copy_to_regular_files(tmp_path):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    source = tmp_path / "producer-work"
    shutil.move(staged / "mixed", source)
    for kind in ("caller", "composition"):
        root = staged / "mixed" / kind
        root.mkdir(parents=True)
        for directory in (source / kind).iterdir():
            (root / directory.name).symlink_to(directory, target_is_directory=True)
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    assert not any(p.is_symlink() for p in out.rglob("*"))
    validate_bundle(out)


def test_native_candidates_with_no_accepted_variants_are_a_successful_result(tmp_path):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    for track in inputs["tracks"]:
        path = staged / "mixed/caller" / f'{track["track_id"]}.caller/analysis.json'
        def reject_all(m):
            m["counts"]["accepted_alts"] = 0
            m["status"] = "no_accepted_variants"
        edit_json(path, reject_all)
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    manifest = validate_bundle(out)
    assert all(g["mixed_population"]["caller"]["metadata"]["counts"] == {
        "native_records": 1, "native_alts": 1, "accepted_alts": 0} for g in manifest["read_groups"])
    assert b"ctg\t2" in (out / "mixed/reads-one/caller/native.vcf").read_bytes()


@pytest.mark.parametrize("damage", ["metadata_symlink", "extra_directory", "fifo", "missing_metadata", "wrong_root"])
def test_product_metadata_and_staging_roots_are_safe(tmp_path, damage):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    directory = staged / "mixed/caller/reads-one.caller"
    if damage == "metadata_symlink":
        target = tmp_path / "metadata.json"
        (directory / "analysis.json").rename(target)
        (directory / "analysis.json").symlink_to(target)
    elif damage == "extra_directory":
        (directory / "nested").mkdir()
    elif damage == "fifo":
        import os
        (directory / "accepted.vcf.gz.tbi").unlink()
        os.mkfifo(directory / "accepted.vcf.gz.tbi")
    elif damage == "missing_metadata":
        (directory / "analysis.json").unlink()
    elif damage == "wrong_root":
        (staged / "mixed/unexpected").mkdir()
    with pytest.raises(ValidationError):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("damage", ["unexpected_empty_directory", "extra_local_file", "skipped_display", "duplicate_track", "skip_only_block", "schema3_skipped"])
def test_stale_files_and_noncanonical_manifest_group_states_are_refused(tmp_path, damage):
    skip = damage in ("skipped_display", "schema3_skipped")
    mixed = damage != "skip_only_block"
    out, _ = mixed_build(tmp_path, inputs_for(mixed, skip or not mixed))
    if damage == "unexpected_empty_directory":
        (out / "mixed/foreign/caller").mkdir(parents=True)
    elif damage == "extra_local_file":
        (out / "mixed/reads-one/caller/stray.local.jbrowse").write_text("{}")
    elif damage == "skipped_display":
        (out / "alignments/display").mkdir()
        (out / "alignments/display/reads-one.1k.bam").write_bytes(b"stale")
    elif damage == "duplicate_track":
        edit_json(out / "manifest.json", lambda m: m["read_groups"].append(copy.deepcopy(m["read_groups"][0])))
    elif damage == "skip_only_block":
        edit_json(out / "manifest.json", lambda m: m["read_groups"][0].update(mixed_population={}))
    elif damage == "schema3_skipped":
        def schema3(m):
            m["schema_version"] = 3
            m.pop("mixed_population")
            m["display_policy"].pop("skip_display_tracks")
        edit_json(out / "manifest.json", schema3)
    with pytest.raises(ValidationError):
        validate_bundle(out)


def test_duplicate_metadata_json_fields_fail_closed(tmp_path):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed/caller/reads-one.caller/analysis.json"
    path.write_text(path.read_text().replace('"schema_version": 1,', '"schema_version": 1, "schema_version": 1,'))
    with pytest.raises(ValidationError, match="duplicate JSON"):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


def test_zero_acgt_with_nonzero_ambiguous_or_gap_observations_has_depth_only(tmp_path):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs, empty=True)
    for track in inputs["tracks"]:
        path = staged / "mixed/composition" / f'{track["track_id"]}.composition/analysis.json'
        edit_json(path, lambda m: m["counts"].update(pileup_observations=20))
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    assert all(g["mixed_population"]["composition"]["metadata"]["fraction_status"] == "no_usable_bases"
               for g in validate_bundle(out)["read_groups"])


# Review fixes: independent tool lists mirror retained native producer metadata, including helpers.
@pytest.mark.parametrize("kind,expected", [
    ("caller", ["bgzip", "freebayes", "python", "samtools", "tabix"]),
    ("composition", ["bgzip", "gzip", "python", "samtools", "tabix", "ucsc-bedgraphtobigwig"]),
])
def test_real_producer_tool_lists_are_preserved_intact(tmp_path, kind, expected):
    out, staged = mixed_build(tmp_path)
    source = staged / "mixed" / kind / f"reads-one.{kind}" / "analysis.json"
    block = validate_bundle(out)["read_groups"][0]["mixed_population"][kind]
    assert [tool["name"] for tool in block["metadata"]["tools"]] == expected
    assert (out / block["metadata_file"]).read_bytes() == source.read_bytes()
    if kind == "composition":
        assert next(tool for tool in block["metadata"]["tools"] if tool["name"] == "gzip")["version"] == "BusyBox 1.36.1"


@pytest.mark.parametrize("name", ["bgzip", "tabix", "htslib", "samtools", "freebayes", "bedGraphToBigWig", "ucsc-bedgraphtobigwig", "python", "python3"])
@pytest.mark.parametrize("damage", ["version", "image"])
def test_headline_executable_and_package_alias_pins_remain_strict(tmp_path, name, damage):
    kind = "caller" if name == "freebayes" else "composition"
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed" / kind / f"reads-one.{kind}" / "analysis.json"
    def change(m):
        canonical_name = {"htslib": "bgzip", "bedGraphToBigWig": "ucsc-bedgraphtobigwig", "python3": "python"}.get(name, name)
        tool = next(tool for tool in m["tools"] if tool["name"] == canonical_name)
        tool["name"] = name
        tool[damage] = "0.0.0" if damage == "version" else TOOLS["samtools" if name in ("python", "python3") else "python"]["image"]
        m["tools"].sort(key=lambda tool: (tool["name"], tool["image"]))
    edit_json(path, change)
    with pytest.raises(ValidationError, match="tool.*pin"):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("name", ["htslib", "bedGraphToBigWig", "python3"])
def test_truthful_headline_aliases_in_their_pinned_images_are_accepted(tmp_path, name):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed/composition/reads-one.composition/analysis.json"
    def change(m):
        original = {"htslib": "bgzip", "bedGraphToBigWig": "ucsc-bedgraphtobigwig", "python3": "python"}[name]
        next(tool for tool in m["tools"] if tool["name"] == original)["name"] = name
        m["tools"].sort(key=lambda tool: (tool["name"], tool["image"]))
    edit_json(path, change)
    qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("key,value", [("name", ""), ("version", ""), ("version", "  "), ("image", ""), ("version", None)])
def test_helper_tool_records_still_require_nonempty_strings(tmp_path, key, value):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed/composition/reads-one.composition/analysis.json"
    edit_json(path, lambda m: next(tool for tool in m["tools"] if tool["name"] == "gzip").update({key: value}))
    with pytest.raises(ValidationError, match="tool strings"):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


def test_ninety_six_group_schema4_manifest_can_exceed_legacy_limit(tmp_path):
    inputs = inputs_for()
    inputs["tracks"] = [{**copy.deepcopy(INPUTS["tracks"][0]), "track_id": f"plate-{i:03}", "order": i}
                        for i in range(96)]
    staged = mixed_stage(tmp_path, inputs, densest={track["track_id"]: 500 for track in inputs["tracks"]})
    # A long but valid literal awk program models substantial per-group command provenance. It is
    # metadata in this opaque packaging fixture; no awk command or producer is executed by this test.
    program = "BEGIN { " + "x += 0; " * 3000 + "print x }"
    for track in inputs["tracks"]:
        path = staged / "mixed/caller" / f'{track["track_id"]}.caller/analysis.json'
        edit_json(path, lambda m: m["commands"].insert(0, {
            "stage": "SAMTOOLS_CALLING_INPUT", "argv": ["awk", program, "canonical.header.sam"]}))
    out = tmp_path / "plate.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    assert 2 * 1024 * 1024 < (out / "manifest.json").stat().st_size < 16 * 1024 * 1024
    assert len(validate_bundle(out)["read_groups"]) == 96


@pytest.mark.parametrize("mixed,limit", [(False, 2 * 1024 * 1024), (True, 16 * 1024 * 1024)])
def test_manifest_reads_keep_bounded_per_schema_limits(tmp_path, mixed, limit):
    out, _ = mixed_build(tmp_path, inputs_for(mixed, False))
    path = out / "manifest.json"
    with path.open("ab") as stream:
        stream.write(b" " * (limit + 1 - path.stat().st_size))
    with pytest.raises(ValidationError, match=f"manifest.json exceeds the {limit}-byte limit"):
        validate_bundle(out)


@pytest.mark.parametrize("argv", [
    ["awk", "-F", r"\t", "-v", "expected=reads-one", '/^@RG/ { n++ } END { exit !(n==1) }', "canonical.header.sam"],
    ["awk", r'/^@RG\t/ { print $0 }', "canonical.header.sam"],
    ["sed", r'/^@RG\t/d', "canonical.header.sam"],
    ["sed", "-e", r'/^@RG/d', "canonical.header.sam"],
    ["sed", r'-e/^@RG/d', "canonical.header.sam"],
    ["sed", r'--expression=/^@RG/d', "canonical.header.sam"],
])
def test_awk_and_sed_program_literals_are_not_mistaken_for_paths(tmp_path, argv):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed/caller/reads-one.caller/analysis.json"
    edit_json(path, lambda m: m["commands"].insert(0, {"stage": "SAMTOOLS_CALLING_INPUT", "argv": argv}))
    out = tmp_path / "out.jbrowse"
    qa_build_bundle.build(inputs, staged, out)
    assert validate_bundle(out)["read_groups"][0]["mixed_population"]["caller"]["metadata"]["commands"][0]["argv"] == argv


@pytest.mark.parametrize("argv", [
    ["samtools", "view", "-o", "/home/private/x.bam"],
    ["samtools", "view", "-o/home/private/x.bam"],
    ["qa_freebayes.py", "--out=/home/private/products"],
    ["qa_freebayes.py", "--out=../products"],
    ["samtools", "view", "-o../products/x.bam"],
    ["samtools", "view", "input/../../private.bam"],
    ["samtools", "view", ".."],
    ["samtools", "view", r"C:\private\x.bam"],
    ["samtools", "view", r"--out=C:\private\x.bam"],
    ["sed", "-e", '/^@RG/d', "/home/private/header.sam"],
    ["sed", "-f", "/home/private/program.sed", "header.sam"],
    ["awk", "-f/home/private/program.awk", "header.sam"],
    ["awk", '/^@RG/ {print $0}', "input/../../header.sam"],
])
def test_absolute_option_paths_and_traversal_are_rejected_outside_program_text(tmp_path, argv):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    path = staged / "mixed/caller/reads-one.caller/analysis.json"
    edit_json(path, lambda m: m["commands"].insert(0, {"stage": "SAMTOOLS_CALLING_INPUT", "argv": argv}))
    with pytest.raises(ValidationError, match="literal relative paths"):
        qa_build_bundle.build(inputs, staged, tmp_path / "out.jbrowse")


@pytest.mark.parametrize("value", [None, "", "../foreign", False, "MISSING"])
def test_malformed_manifest_reference_id_is_a_validation_error(tmp_path, value):
    out, _ = mixed_build(tmp_path)
    def change(m):
        if value == "MISSING":
            m["reference"].pop("id")
        else:
            m["reference"]["id"] = value
    edit_json(out / "manifest.json", change)
    with pytest.raises(ValidationError, match=r"Manifest reference\.id must be a safe nonempty identifier"):
        validate_bundle(out)


@pytest.mark.parametrize("key", ["display_ceiling", "display_seed"])
@pytest.mark.parametrize("value", ["MISSING", "42", True, -1])
def test_missing_or_invalid_input_display_policy_has_specific_diagnostic(tmp_path, key, value):
    inputs = inputs_for()
    staged = mixed_stage(tmp_path, inputs)
    damaged = copy.deepcopy(inputs)
    if value == "MISSING":
        damaged["run"].pop(key)
    else:
        damaged["run"][key] = value
    with pytest.raises(ValidationError, match=r"Bundle inputs run\." + key):
        qa_build_bundle.build(damaged, staged, tmp_path / "out.jbrowse")
    with pytest.raises(ValidationError, match=r"Bundle inputs run\." + key):
        levels_from_dir(staged / "levels", damaged)


@pytest.mark.parametrize("dense", [False, True])
def test_skipped_readme_retains_applicable_tips_and_conditional_density_guidance(tmp_path, dense):
    out, _ = mixed_build(tmp_path, inputs_for(True, True),
                         densest={"reads-one": 3_000_000 if dense else 500, "long-reads-ont": 500})
    text = (out / "README.txt").read_text()
    assert "Score > Scale type > Log scale" in text
    assert '"Max layout height reached"' in text
    assert ("Dense regions will not render; sampled display tracks disabled; use coverage." in text) is dense
    assert "Caller and composition both use the canonical full BAM" in text
    assert "never a sampled display BAM" in text
    assert "N-containing accepted records are observations against unknown reference bases, not evidence of mutation or mixture." in text


def test_both_false_keeps_schema3_readme_and_config_golden_bytes(tmp_path):
    # Golden bytes from the reviewed, green 85f845a default-state fixture. Independent review also
    # compared schema-3 outputs against 7f94c5e and found byte identity. No tmp path is needed at runtime.
    out, _ = mixed_build(tmp_path, inputs_for(False, False))
    expected = {"README.txt": "7ba2c2be0b7173e536103d57a4d472e6fbcd7f0b04b29661748b9fb72237230c",
                "README.html": "21d7224be0baf61d8281e867654fd2ad203da52e28509b49105a3c846d09f64d",
                "config.json": "7d94e08fe2042b53262451e7437af421effb102e529f581501d53dd02bcd4986"}
    assert {name: hashlib.sha256((out / name).read_bytes()).hexdigest() for name in expected} == expected


@pytest.mark.parametrize("mixed,skip", [(True, False), (False, True), (True, True)])
@pytest.mark.parametrize("damage", ["opposite", "missing_flag", "missing_run", "integer", "string", "null"])
def test_schema4_run_skip_flag_matches_policy_and_boolean_type(tmp_path, mixed, skip, damage):
    out, _ = mixed_build(tmp_path, inputs_for(mixed, skip))
    def change(m):
        if damage == "missing_run":
            m.pop("run")
        elif damage == "missing_flag":
            m["run"].pop("skip_display_tracks")
        else:
            m["run"]["skip_display_tracks"] = {"opposite": not skip, "integer": int(skip), "string": str(skip).lower(), "null": None}[damage]
    edit_json(out / "manifest.json", change)
    with pytest.raises(ValidationError, match=r"Schema 4 run\.skip_display_tracks must be a boolean matching display_policy"):
        validate_bundle(out)


def test_schema3_run_provenance_validation_behavior_stays_unchanged(tmp_path):
    out, _ = mixed_build(tmp_path, inputs_for(False, False))
    edit_json(out / "manifest.json", lambda m: m["run"].update(skip_display_tracks="legacy-unvalidated-provenance"))
    assert validate_bundle(out)["schema_version"] == 3
