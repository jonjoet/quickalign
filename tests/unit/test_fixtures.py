import importlib.util
from pathlib import Path

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"


def _generator():
    spec = importlib.util.spec_from_file_location("make_fixtures", FIXTURES / "make_fixtures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_fixture_matches_generator(tmp_path):
    generated = _generator().make_fixtures(tmp_path / "f")
    names = sorted(p.relative_to(generated).as_posix() for p in generated.rglob("*") if p.is_file())
    committed = sorted(p.relative_to(FIXTURES).as_posix() for p in FIXTURES.rglob("*")
                       if p.is_file() and p.name != "make_fixtures.py")
    assert names == committed
    for name in names:
        assert (generated / name).read_bytes() == (FIXTURES / name).read_bytes(), name


def test_legacy_tsv_is_tab_separated_with_empty_read2():
    lines = (FIXTURES / "read-groups.tsv").read_text().splitlines()
    assert lines[0] == "label\ttechnology\tlayout\tread1\tread2"
    assert lines[1] == "Short reads\tillumina\tsingle\tshort read's (lane 1).fastq\t"
