import gzip
import subprocess
import sys
from pathlib import Path

import pytest

from qa_common import ValidationError
from qa_scale_coverage import qualifying_reads, scale

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from strand_bgzf import block, write_bgzf


def flagstat(n=3, duplicates=0):
    return (
        f"{duplicates} + 2 primary duplicates\n"
        "7 + 5 mapped (87.50% : 100.00%)\n"
        f"{n} + 2 primary mapped (75.00% : 100.00%)\n"
    )


def test_denominator():
    assert qualifying_reads(flagstat(), "ref.group") == 3
    assert qualifying_reads(flagstat(0), "ref.group") == 0
    with pytest.raises(ValidationError, match=r"ref\.group.*5.*primary duplicates"):
        qualifying_reads(flagstat(duplicates=5), "ref.group")


@pytest.mark.parametrize("bad", [
    "", "0 + 0 primary duplicates\n", "3 + 0 primary mapped (100.00% : N/A)\n",
    flagstat() + flagstat(), flagstat().replace("3 + 2 primary mapped", "-3 + 2 primary mapped"),
    flagstat().replace("0 + 2 primary duplicates", "0 + x primary duplicates"),
    flagstat().replace("3 + 2 primary mapped", "prefix 3 + 2 primary mapped"),
    flagstat().replace("75.00% : 100.00%", "bogus"),
])
def test_invalid_report(bad):
    with pytest.raises(ValidationError, match=r"ref\.group.*primary (duplicates|mapped)"):
        qualifying_reads(bad, "ref.group")


@pytest.mark.parametrize("n", [0, 3, 10**14])
@pytest.mark.parametrize("bgzf", [False, True])
def test_scaling(tmp_path, n, bgzf):
    source, output = tmp_path / "input.gz", tmp_path / "scaled.gz"
    intervals = [b"chr1\t0\t1", b"chr1\t1\t3", b"chr2\t0\t1", b"chr2\t1\t9"]
    depths = [0, -1, 2, 10**20]
    rows = [interval + b"\t%d\n" % depth for interval, depth in zip(intervals, depths)]
    if bgzf:
        write_bgzf(source, rows)
    else:
        source.write_bytes(gzip.compress(b"".join(rows)))
    scale(source, output, n, "ref.group")
    scores = [b"0" if not n or not d else repr(d * 1_000_000 / n).encode() for d in depths]
    assert gzip.decompress(output.read_bytes()) == b"".join(
        interval + b"\t" + score + b"\n" for interval, score in zip(intervals, scores)
    )
    assert output.read_bytes()[4:8] == bytes(4)


def test_empty_stream(tmp_path):
    source, output = tmp_path / "input.gz", tmp_path / "scaled.gz"
    source.write_bytes(gzip.compress(b""))
    scale(source, output, 0, "ref.group")
    assert gzip.decompress(output.read_bytes()) == b""


@pytest.mark.parametrize("factor", ["0.0412", "1e-12", "1e12"])
def test_supplied_factor(tmp_path, factor):
    source, output = tmp_path / "input.gz", tmp_path / "scaled.gz"
    source.write_bytes(gzip.compress(b"chr1\t0\t1\t-3\nchr1\t1\t2\t0\nchr1\t2\t3\t7\n"))
    result = run_scaler(source, output, "--factor", factor)
    assert result.returncode == 0, result.stderr
    assert gzip.decompress(output.read_bytes()).decode() == (
        f"chr1\t0\t1\t{-3 * float(factor)!r}\nchr1\t1\t2\t0\nchr1\t2\t3\t{7 * float(factor)!r}\n"
    )


@pytest.mark.parametrize("options,message", [
    pytest.param((), "one of the arguments --flagstat --factor is required", id="neither"),
    pytest.param(("--flagstat", "missing", "--factor", "1"),
                 "argument --factor: not allowed with argument --flagstat", id="both"),
])
def test_scaling_option_group(tmp_path, options, message):
    output = tmp_path / "scaled.gz"
    result = run_scaler(tmp_path / "input.gz", output, *options)
    assert result.returncode == 2, result.stderr
    assert message in result.stderr
    assert not output.exists()


@pytest.mark.parametrize("bad", ["", "NA", "inf", "NaN", "0", "-1", "0x10", "1d", "1e400", "1e-400",
                                 "9e-13", "2e12", "1_000", "true"])
def test_invalid_scaling_factor(tmp_path, bad):
    output = tmp_path / "scaled.gz"
    result = run_scaler(tmp_path / "input.gz", output, "--factor", bad)
    assert result.returncode != 0
    assert "must be a number from 1e-12 to 1e12" in result.stderr
    assert not output.exists()


def run_scaler(source, output, *options):
    return subprocess.run([
        sys.executable, str(Path(__file__).resolve().parents[2] / "bin/qa_scale_coverage.py"),
        "--track", "ref.group", "--bedgraph", str(source), "--output", str(output), *options,
    ], capture_output=True, text=True)


@pytest.mark.parametrize("bad", [
    b"chr1\t1\t0\t0\n", b"chr1\t-1\t2\t1\n", b"chr1\t0\t2\t1.2\n",
    b"chr1\t0\t2\t1_0\n", b"chr1\t0\t2\n", b"\t0\t2\t0\n", b"truncated", b"", b"not gzip",
    pytest.param(b"bgzf-block-boundary", id="bgzf-block-boundary"),
    pytest.param(b"chr1\t1\t2\t96", id="unterminated-row"),
])
def test_invalid_input(tmp_path, bad):
    source, output = tmp_path / "input.gz", tmp_path / "ref.group.bedgraph.gz"
    if bad == b"bgzf-block-boundary":
        first = block(b"chr1\t0\t1\t1\n")
        write_bgzf(source, [b"chr1\t0\t1\t1\n", b"chr1\t1\t2\t96962\n"])
        source.write_bytes(source.read_bytes()[:len(first)])
    elif bad == b"truncated":
        source.write_bytes(gzip.compress(b"chr1\t0\t2\t1\n")[:-1])
    elif b"\t" in bad:
        source.write_bytes(gzip.compress(b"chr1\t0\t1\t1\n" + bad))
    else:
        source.write_bytes(bad)
    report = tmp_path / "report.txt"
    report.write_text(flagstat())
    result = run_scaler(source, output, "--flagstat", str(report))
    assert result.returncode == 1
    assert result.stderr.startswith("quickalign: ref.group:")
    assert result.stderr.count("\n") == 1
    if bad == b"bgzf-block-boundary":
        assert "missing BGZF EOF marker" in result.stderr
    assert not output.exists()
