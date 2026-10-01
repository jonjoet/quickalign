import gzip
import json
import subprocess
from pathlib import Path

import pytest

import qa_prepare_reference as prep
from qa_common import ValidationError

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "qa_prepare_reference.py"


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def test_read_contigs_keeps_fasta_order_and_lengths(tmp_path):
    fasta = _write(tmp_path / "r.fa", ">b desc\nACGT\nAC\n\n>a\nAAAA\n")
    assert list(prep.read_contigs(fasta).items()) == [("b", 6), ("a", 4)]


@pytest.mark.parametrize("text, message", [
    (">a\nAC\n>a\nGT\n", "duplicate sequence identifier"),
    ("ACGT\n>a\nAC\n", "sequence before its first header"),
    (">\nACGT\n", "empty identifier"),
    (">a\n>b\nAC\n", "sequence 'a' is empty"),
    ("", "contains no sequences"),
])
def test_read_contigs_rejects_malformed(tmp_path, text, message):
    with pytest.raises(ValidationError, match=message):
        prep.read_contigs(_write(tmp_path / "r.fa", text))


def test_read_contigs_rejects_overlong_contig(tmp_path, monkeypatch):
    monkeypatch.setattr(prep, "MAX_CONTIG_LENGTH", 5)
    with pytest.raises(ValidationError, match="longer than the supported 5 bases"):
        prep.read_contigs(_write(tmp_path / "r.fa", ">a\nACG\nTAC\n"))


def test_annotation_sorted_directives_kept_fasta_dropped(tmp_path):
    source = _write(tmp_path / "a.gff3", (
        "##gff-version 3\n"
        "chr2\tsrc\tgene\t5\t9\t.\t+\t.\tID=b\n"
        "#late comment\n"
        "chr1\tsrc\tgene\t7\t8\t.\t-\t.\tID=c\n"
        "chr1\tsrc\tgene\t2\t8\t.\t?\t.\tID=a;Note=x%3By\n"
        "##FASTA\n>chr1\nACGT\n"
    ))
    out = tmp_path / "out.gff3"
    prep.normalize_annotation(source, out, {"chr1": 10, "chr2": 10})
    assert out.read_text().splitlines() == [
        "##gff-version 3",
        "chr1\tsrc\tgene\t2\t8\t.\t?\t.\tID=a;Note=x%3By",
        "chr1\tsrc\tgene\t7\t8\t.\t-\t.\tID=c",
        "chr2\tsrc\tgene\t5\t9\t.\t+\t.\tID=b",
    ]


def test_annotation_accepts_gzip(tmp_path):
    source = tmp_path / "a.gff3.gz"
    source.write_bytes(gzip.compress(b"chr1\ts\tgene\t1\t4\t.\t+\t.\tID=a\n"))
    out = tmp_path / "out.gff3"
    prep.normalize_annotation(source, out, {"chr1": 4})
    assert out.read_text() == "chr1\ts\tgene\t1\t4\t.\t+\t.\tID=a\n"


@pytest.mark.parametrize("row, message", [
    ("chrX\ts\tgene\t1\t4\t.\t+\t.\tID=a", "unknown reference sequence 'chrX'"),
    ("chr1\ts\tgene\t0\t4\t.\t+\t.\tID=a", "outside chr1"),
    ("chr1\ts\tgene\t3\t2\t.\t+\t.\tID=a", "outside chr1"),
    ("chr1\ts\tgene\t1\t99\t.\t+\t.\tID=a", "outside chr1"),
    ("chr1\ts\tgene\ta\t4\t.\t+\t.\tID=a", "invalid coordinates"),
    ("chr1\ts\tgene\t1\t4\t.\t+", "exactly nine columns"),
    ("chr1\ts\tgene\t1\t4\tnan\t+\t.\tID=a", "invalid score"),
    ("chr1\ts\tgene\t1\t4\t.\tx\t.\tID=a", "invalid strand"),
    ("chr1\ts\tgene\t1\t4\t.\t+\t3\tID=a", "invalid phase"),
])
def test_annotation_rejects_bad_rows(tmp_path, row, message):
    source = _write(tmp_path / "a.gff3", row + "\n")
    with pytest.raises(ValidationError, match=message):
        prep.normalize_annotation(source, tmp_path / "o.gff3", {"chr1": 10})


def test_annotation_accepts_origin_spanning_feature_on_circular_landmark(tmp_path):
    # GFF3 spec, "Circular Genomes": end = end position + landmark length. The landmark may follow its features.
    source = _write(tmp_path / "a.gff3", (
        "p1\ts\tCDS\t8\t12\t.\t+\t0\tID=wrap\n"
        "p1\ts\tregion\t1\t10\t.\t+\t.\tID=p1;Is_circular=true\n"
    ))
    out = tmp_path / "out.gff3"
    prep.normalize_annotation(source, out, {"p1": 10})
    assert out.read_text().splitlines() == [
        "p1\ts\tregion\t1\t10\t.\t+\t.\tID=p1;Is_circular=true",
        "p1\ts\tCDS\t8\t12\t.\t+\t0\tID=wrap",
    ]


@pytest.mark.parametrize("row", [
    "p1\ts\tCDS\t11\t12\t.\t+\t.\tID=a",   # start past the end of the landmark
    "p1\ts\tCDS\t8\t18\t.\t+\t.\tID=a",    # longer than the circle
    "p1\ts\tCDS\t8\t7\t.\t+\t.\tID=a",     # end before start
    "p2\ts\tCDS\t8\t12\t.\t+\t.\tID=a",    # p2 is not marked Is_circular
])
def test_annotation_circular_bounds_still_enforced(tmp_path, row):
    source = _write(tmp_path / "a.gff3", (
        "p1\ts\tregion\t1\t10\t.\t+\t.\tID=p1;Is_circular=true\n" + row + "\n"
    ))
    with pytest.raises(ValidationError, match="are outside p"):
        prep.normalize_annotation(source, tmp_path / "o.gff3", {"p1": 10, "p2": 10})


def test_annotation_without_features_is_rejected(tmp_path):
    source = _write(tmp_path / "a.gff3", "##gff-version 3\n##FASTA\n>chr1\nAC\n")
    with pytest.raises(ValidationError, match="no feature rows"):
        prep.normalize_annotation(source, tmp_path / "o.gff3", {"chr1": 2})


def test_cli_writes_outputs_even_when_input_is_named_assembly_fasta(tmp_path):
    fasta = _write(tmp_path / "input" / "assembly.fasta", ">c1\nACGTACGT\n>c2\nAC\n")
    gff = _write(tmp_path / "input" / "g.gff3", "c1\ts\tgene\t1\t8\t.\t+\t.\tID=a\n")
    subprocess.run(["python3", str(SCRIPT), "--fasta", str(fasta), "--gff", str(gff)], cwd=tmp_path, check=True)
    assert (tmp_path / "assembly.fasta").read_bytes() == fasta.read_bytes()
    assert not (tmp_path / "assembly.fasta").is_symlink()
    assert json.loads((tmp_path / "contigs.json").read_text()) == [["c1", 8], ["c2", 2]]
    assert (tmp_path / "features.sorted.gff3").read_text().startswith("c1\ts\tgene")


def test_cli_without_gff_writes_no_annotation(tmp_path):
    fasta = _write(tmp_path / "input" / "r.fa", ">c1\nACGT\n")
    subprocess.run(["python3", str(SCRIPT), "--fasta", str(fasta)], cwd=tmp_path, check=True)
    assert (tmp_path / "assembly.fasta").is_file()
    assert json.loads((tmp_path / "contigs.json").read_text()) == [["c1", 4]]
    assert not (tmp_path / "features.sorted.gff3").exists()


def test_cli_reports_validation_errors_on_one_line(tmp_path):
    fasta = _write(tmp_path / "input" / "r.fa", ">c1\nAC\n>c1\nAC\n")
    gff = _write(tmp_path / "input" / "g.gff3", "c1\ts\tgene\t1\t2\t.\t+\t.\tID=a\n")
    result = subprocess.run(["python3", str(SCRIPT), "--fasta", str(fasta), "--gff", str(gff)],
                            cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1
    assert result.stderr.strip() == "quickalign: Reference FASTA has duplicate sequence identifier: c1"
