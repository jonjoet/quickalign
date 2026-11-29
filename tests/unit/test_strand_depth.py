import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest

import qa_strand_depth
from qa_common import ValidationError
from qa_strand_depth import merge

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from strand_bgzf import write_bgzf


SINGLE = "mosdepth-orientation-v1"
PAIRED = "mosdepth-subtraction-v1"


def run(tmp_path, rows, *, method=SINGLE, library="forward", bad_eof=None, corrupt=None):
    fai = tmp_path / "assembly.fasta.fai"
    fai.write_text("zero\t3\nz\t10\nmiddle\t2\na\t5\nlast\t1\n")
    paths = {}
    for role, text in rows.items():
        paths[role] = tmp_path / f"{role}.bed.gz"
        write_bgzf(paths[role], [text.encode()], eof=role != bad_eof)
    if corrupt:
        data = bytearray(paths[corrupt].read_bytes())
        data[-36] ^= 1  # CRC of the last nonempty BGZF block
        paths[corrupt].write_bytes(data)
    plus, minus = tmp_path / "plus.bedgraph.gz", tmp_path / "minus.bedgraph.gz"
    merge("group", method, library, fai, paths, plus, minus)
    for path in (plus, minus):
        assert path.read_bytes()[4:8] == bytes(4)
    return gzip.open(plus, "rt").read(), gzip.open(minus, "rt").read()


@pytest.mark.parametrize("library", ["forward", "reverse"])
def test_staggered_paired(tmp_path, library):
    outputs = run(tmp_path, {
        "u": "z\t0\t7\t5\nz\t7\t10\t6\na\t0\t5\t12345678900\n",
        "x2": "z\t0\t3\t2\nz\t3\t8\t3\nz\t8\t10\t3\n",
        "y2": "z\t0\t3\t0\nz\t3\t10\t1\n",
        "a": "z\t0\t4\t0\nz\t4\t10\t1\n",
        "b": "z\t0\t8\t0\nz\t8\t10\t1\n",
    }, method=PAIRED, library=library)
    f = [("z", 0, 4, 3), ("z", 4, 7, 2), ("z", 7, 8, 3), ("z", 8, 10, 4), ("a", 0, 5, 12345678900)]
    r = [("z", 0, 4, 2), ("z", 4, 8, 3), ("z", 8, 10, 2), ("a", 0, 5, 0)]
    if library == "reverse":
        f, r = r, f

    def expected(intervals, sign):
        return ("zero\t0\t3\t0\n"
                + "".join(f"{c}\t{i}\t{j}\t{sign * v}\n" for c, i, j, v in intervals if c == "z")
                + "middle\t0\t2\t0\n"
                + f"a\t0\t5\t{sign * intervals[-1][-1]}\nlast\t0\t1\t0\n")

    assert outputs == (expected(f, 1), expected(r, -1))


def test_single_with_empty_reverse(tmp_path):
    rows = "z\t0\t3\t1\nz\t3\t10\t1\n"
    plus, minus = run(tmp_path, {"u": rows, "f": rows, "v": ""})
    assert "z\t0\t10\t1\n" in plus
    assert minus == "zero\t0\t3\t0\nz\t0\t10\t0\nmiddle\t0\t2\t0\na\t0\t5\t0\nlast\t0\t1\t0\n"


@pytest.mark.parametrize("data,match", [
    ("z\t1\t10\t0\n", "starting at 0"),
    ("z\t0\t4\t0\nz\t5\t10\t0\n", "starting at 4"),
    ("z\t0\t4\t0\na\t0\t5\t0\n", "incomplete contig tiling"),
    ("z\t0\t4\t0\n", "incomplete contig at EOF"),
    ("z\t0\t10\t-1\n", "nonnegative"),
    ("z\t0\t10\t1.5\n", "invalid depth row"),
    ("z\t0\t0\t0\n", "starting at 0"),
    ("z\t0\t11\t0\n", "starting at 0"),
    ("z\t0\t7\t0\nz\t6\t10\t0\n", "starting at 7"),
    ("a\t0\t5\t0\nz\t0\t10\t0\n", "FAI order"),
    ("unknown\t0\t1\t0\n", "unknown contig"),
])
def test_invalid_tiling(tmp_path, data, match):
    with pytest.raises(ValidationError, match=f"group V .*{match}"):
        run(tmp_path, {"u": "", "f": "", "v": data})
    assert not list(tmp_path.glob("*.bedgraph.gz"))


def test_bgzf_integrity(tmp_path):
    rows = {"u": "z\t0\t10\t0\n", "f": "", "v": ""}
    with pytest.raises(ValidationError, match="group U .*missing BGZF EOF"):
        run(tmp_path, rows, bad_eof="u")
    with pytest.raises(ValidationError, match="group U .*CRC check failed"):
        run(tmp_path, rows, corrupt="u")


@pytest.mark.parametrize("x,y", [(2, 0), (0, 1)])
def test_invalid_arithmetic(tmp_path, x, y):
    with pytest.raises(ValidationError, match=r"group U/X2/Y2/A/B z:0-10: R=.*outside"):
        run(tmp_path, {"u": "z\t0\t10\t1\n", "x2": f"z\t0\t10\t{x}\n", "y2": f"z\t0\t10\t{y}\n",
                       "a": "", "b": ""}, method=PAIRED)
    with pytest.raises(ValidationError, match=r"group U/F/V z:0-10: F\+V=1 differs from U=0"):
        run(tmp_path, {"u": "", "f": "z\t0\t10\t1\n", "v": ""})


def test_pass_order_does_not_change_operand_binding(tmp_path, monkeypatch):
    methods = json.loads(qa_strand_depth.METHODS_PATH.read_text())
    methods[SINGLE]["passes"].reverse()
    descriptor = tmp_path / "methods.json"
    descriptor.write_text(json.dumps(methods))
    monkeypatch.setattr(qa_strand_depth, "METHODS_PATH", descriptor)
    plus, minus = run(tmp_path, {"u": "z\t0\t10\t3\n", "f": "z\t0\t10\t2\n", "v": "z\t0\t10\t1\n"})
    assert "z\t0\t10\t2\n" in plus
    assert "z\t0\t10\t-1\n" in minus


@pytest.mark.parametrize("changes", [
    {"minus_sign": 1},
    {"library": {"forward": ["V", "F"], "reverse": ["F", "V"]}},
    {"formula": "F - V = U"},
])
def test_contradictory_recipe_is_rejected(tmp_path, monkeypatch, changes):
    methods = json.loads(qa_strand_depth.METHODS_PATH.read_text())
    methods[SINGLE].update(changes)
    descriptor = tmp_path / "methods.json"
    descriptor.write_text(json.dumps(methods))
    monkeypatch.setattr(qa_strand_depth, "METHODS_PATH", descriptor)
    with pytest.raises(ValidationError, match="contradicts the implemented formula or sign convention"):
        run(tmp_path, {"u": "", "f": "", "v": ""})


def test_optimized_python_checks_trailing_rows(tmp_path):
    fai = tmp_path / "assembly.fasta.fai"
    fai.write_text("c\t1\n")
    passes = tmp_path / "passes"
    passes.mkdir()
    total = tmp_path / "total.gz"
    write_bgzf(total, [b"c\t0\t1\t0\n"])
    write_bgzf(passes / "f.per-base.bed.gz", [])
    write_bgzf(passes / "v.per-base.bed.gz", [b"c\t0\t1\t0\nextra\t0\t1\t0\n"])
    result = subprocess.run([
        sys.executable, "-O", qa_strand_depth.__file__, "--track", "trailing", "--method", SINGLE,
        "--library", "forward", "--fai", str(fai), "--total", str(total), "--pass-dir", str(passes),
    ], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1
    assert "trailing V" in result.stderr and "unknown contig" in result.stderr
    assert not list(tmp_path.glob("*.bedgraph.gz"))
