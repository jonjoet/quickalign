import zipfile

import pytest

import qa_mapping_summary
import qa_zip_bundle
from qa_common import ValidationError


def test_zip_roots_entries_and_skips_local_config(tmp_path):
    bundle = tmp_path / "s_refA.jbrowse"
    (bundle / "alignments").mkdir(parents=True)
    (bundle / "config.json").write_text("{}")
    (bundle / "alignments" / "a.bam").write_bytes(b"bam")
    (bundle / "s_refA.local.jbrowse").write_text("{}")
    archive = tmp_path / "s_refA.jbrowse.zip"
    qa_zip_bundle.zip_bundle(bundle, archive)
    with zipfile.ZipFile(archive) as z:
        assert sorted(z.namelist()) == ["s_refA.jbrowse/alignments/a.bam", "s_refA.jbrowse/config.json"]
        assert z.testzip() is None
    assert not (tmp_path / "s_refA.jbrowse.zip.partial").exists()


def test_zip_rejects_symlinks_inside_bundle(tmp_path):
    bundle = tmp_path / "b.jbrowse"
    bundle.mkdir()
    (tmp_path / "x").write_text("x")
    (bundle / "link").symlink_to(tmp_path / "x")
    with pytest.raises(ValidationError, match="symlink"):
        qa_zip_bundle.zip_bundle(bundle, tmp_path / "b.jbrowse.zip")


def test_summary_orders_by_reference_then_samplesheet():
    docs = [
        {"reference": "refB", "reference_order": 1, "bundle": "f_refB.jbrowse", "read_groups": [
            {"track_id": "t2", "label": "L2", "technology": "nanopore", "layout": "single", "order": 1, "mapped": 0, "total": 0},
            {"track_id": "t1", "label": "L, 1", "technology": "illumina", "layout": "paired", "order": 0, "mapped": 1, "total": 4}]},
        {"reference": "refA", "reference_order": 0, "bundle": "f_refA.jbrowse", "read_groups": [
            {"track_id": "t1", "label": "L, 1", "technology": "illumina", "layout": "paired", "order": 0, "mapped": 3, "total": 4}]},
    ]
    rows = qa_mapping_summary.summarize(docs)
    assert [(r[0], r[2], r[8]) for r in rows] == [("refA", "t1", "75.00"), ("refB", "t1", "25.00"), ("refB", "t2", "NA")]
    assert qa_mapping_summary.HEADER[-1] == "mapped_percent"
