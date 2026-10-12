import gzip
import json
import subprocess
from pathlib import Path

import pytest

import qa_check_reads as reads
from qa_common import ValidationError

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "qa_check_reads.py"


def rec(name, seq="ACGT"):
    return f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n"


def write(path: Path, text: str, gz=False) -> Path:
    path.write_bytes(gzip.compress(text.encode(), mtime=0) if gz else text.encode())
    return path


def test_single_counts_records_including_zero_length_and_trailing_blanks(tmp_path):
    fq = write(tmp_path / "r.fq", rec("a") + rec("b", "") + "\n\n")
    assert reads.check_single(fq) == {"records": 2}


def test_single_accepts_consistent_mate_designators(tmp_path):
    assert reads.check_single(write(tmp_path / "r.fq", rec("r/1 1:N:0:1") + rec("s 2:N:0:1"))) == {"records": 2}


def test_gzip_single_is_read(tmp_path):
    assert reads.check_single(write(tmp_path / "r.fq.gz", rec("a"), gz=True)) == {"records": 1}


@pytest.mark.parametrize("text, message", [
    (rec("a") + "\n" + rec("b"), "blank lines between records"),
    (rec("a") + "@b\nAC\n", "ends inside a record"),
    ("@a\nACGT\n-\nIIII\n", "separator does not begin with '\\+'"),
    ("@a\nACGT\n+\nIII\n", "lengths differ"),
    ("a\nACGT\n+\nIIII\n", "header does not begin with '@'"),
    ("@\nACGT\n+\nIIII\n", "empty read identifier"),
    ("", "has no reads"),
    ("@r/1 2:N:0:1\nACGT\n+\nIIII\n", "line 1: FASTQ header has conflicting mate designators"),
])
def test_single_rejects_malformed(tmp_path, text, message):
    with pytest.raises(ValidationError, match=message):
        reads.check_single(write(tmp_path / "r.fq", text))


def test_truncated_gzip_is_fatal(tmp_path):
    whole = gzip.compress((rec("a") * 50).encode(), mtime=0)
    fq = tmp_path / "r.fq.gz"
    fq.write_bytes(whole[: len(whole) // 2])
    with pytest.raises(ValidationError, match="Could not read FASTQ r.fq.gz"):
        reads.check_single(fq)


@pytest.mark.parametrize("h1, h2", [("p/1", "p/2"), ("p 1:N:0:1", "p 2:N:0:1"), ("p", "p")])
def test_paired_accepts_compatible_mate_names(tmp_path, h1, h2):
    r1 = write(tmp_path / "a.fq", rec(h1))
    r2 = write(tmp_path / "b.fq", rec(h2))
    assert reads.check_paired(r1, r2, "grp") == {"records": 2, "pairs": 1}


@pytest.mark.parametrize("r1, r2, message", [
    (rec("p/1") + rec("q/1"), rec("p/2"), "unequal record counts"),
    (rec("p/1"), rec("q/2"), "incompatible mate identifiers"),
    (rec("p/2"), rec("p/1"), "incompatible mate identifiers"),
    (rec("p/1 2:N:0"), rec("p/2"), "conflicting mate designators"),
])
def test_paired_rejects_mismatches(tmp_path, r1, r2, message):
    with pytest.raises(ValidationError, match=message):
        reads.check_paired(write(tmp_path / "a.fq", r1), write(tmp_path / "b.fq", r2), "grp")


def test_consecutive_pairs_may_not_share_a_read_name(tmp_path):
    """minimap2 groups a fragment by name, so `p,p,p,p` would become one four-read fragment."""
    repeated = rec("p/1") + rec("p/1") + rec("q/1"), rec("p/2") + rec("p/2") + rec("q/2")
    with pytest.raises(ValidationError, match="Read pairs 1 and 2 in grp have the same read name"):
        reads.check_paired(write(tmp_path / "a.fq", repeated[0]), write(tmp_path / "b.fq", repeated[1]), "grp")
    interleaved = rec("q/1") + rec("q/2") + rec("p 1:N:0") + rec("p 2:N:0") + rec("p/1") + rec("p/2")
    with pytest.raises(ValidationError, match="Read pairs 2 and 3 in grp have the same read name"):
        reads.check_interleaved(write(tmp_path / "i.fq", interleaved), "grp")
    # A name that returns later, or repeats in a single-end file, is not a pairing hazard.
    apart = rec("p/1") + rec("q/1") + rec("p/1"), rec("p/2") + rec("q/2") + rec("p/2")
    assert reads.check_paired(write(tmp_path / "c.fq", apart[0]), write(tmp_path / "d.fq", apart[1]), "grp") == \
        {"records": 6, "pairs": 3}
    assert reads.check_single(write(tmp_path / "s.fq", rec("p") + rec("p"))) == {"records": 2}


def test_interleaved_counts_pairs_and_rejects_odd(tmp_path):
    ok = write(tmp_path / "i.fq", rec("p/1") + rec("p/2"))
    assert reads.check_interleaved(ok, "grp") == {"records": 2, "pairs": 1}
    odd = write(tmp_path / "o.fq", rec("p/1") + rec("p/2") + rec("q/1"))
    with pytest.raises(ValidationError, match="odd record count"):
        reads.check_interleaved(odd, "grp")


def test_cli_writes_report_and_fails_with_one_line(tmp_path):
    fq = write(tmp_path / "short read's (lane 1).fastq", rec("a"))
    out = tmp_path / "t.reads.json"
    subprocess.run(["python3", str(SCRIPT), "--layout", "single", "--name", "t", "--read1", str(fq),
                    "--out", str(out)], check=True)
    assert json.loads(out.read_text()) == {"records": 1}
    bad = subprocess.run(["python3", str(SCRIPT), "--layout", "paired", "--name", "t", "--read1", str(fq),
                          "--out", str(out)], capture_output=True, text=True)
    assert bad.returncode == 1
    assert bad.stderr.strip() == "quickalign: layout 'paired' requires --read2"
