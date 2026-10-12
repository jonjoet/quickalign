import pytest

from qa_bundle import parse_level
from qa_common import ValidationError
from qa_display_skipped import skipped


def test_one_skipped_level_per_target_from_the_first_densest_window(tmp_path):
    counts = tmp_path / "counts.tsv"
    counts.write_text("z:part\t0\t100\t30\na\t0\t50\t30\n")   # a tie breaks in BED order, as in SAMTOOLS_DISPLAY
    skipped(counts, "track", [10, 2_000_000], 2_500_000, 7, tmp_path / "out")
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == ["track.10.level.tsv", "track.2M.level.tsv"]
    for name, target in (("track.10.level.tsv", 10), ("track.2M.level.tsv", 2_000_000)):
        level = parse_level((tmp_path / "out" / name).read_text())
        assert (level.track_id, level.status, level.target, level.ceiling, level.seed) == \
            ("track", "skipped", target, 2_500_000, 7)
        assert level.source.as_dict() == {"contig": "z:part", "start": 0, "end": 100, "count": 30}
        assert (level.probability, level.records, level.display) == (None, None, None)


def test_a_track_with_no_records_is_still_skipped(tmp_path):
    counts = tmp_path / "counts.tsv"
    counts.write_text("a\t0\t50\t0\n")
    skipped(counts, "track", [10], 40, 7, tmp_path / "out")
    assert parse_level((tmp_path / "out" / "track.10.level.tsv").read_text()).source.count == 0


@pytest.mark.parametrize("text,message", [
    ("", "nonempty"), ("a\t0\t1\t-1\n", "Malformed"), ("a\t0\t1\t2\textra\n", "Malformed"), ("\t0\t1\t2\n", "Malformed"),
    ("a\t0\t0\t2\n", "extent"), ("a\t0\t1\t2\na\t0\t2\t3\n", "Duplicate or out-of-order window"),
    ("a\t0\t1\t2\nb\t0\t1\t2\na\t1\t2\t2\n", "Out-of-order contig"),
])
def test_bad_counts_fail_before_anything_is_written(tmp_path, text, message):
    counts = tmp_path / "counts.tsv"
    counts.write_text(text)
    with pytest.raises(ValidationError, match=message):
        skipped(counts, "x", [1], 2, 0, tmp_path / "out")
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("targets,ceiling,seed", [([], 10, 0), ([1, 1], 10, 0), ([10], 10, 0), ([0], 10, 0), ([1], 10, -1)])
def test_bad_policy(tmp_path, targets, ceiling, seed):
    with pytest.raises(ValidationError, match="Invalid display policy"):
        skipped(tmp_path / "absent", "x", targets, ceiling, seed, tmp_path / "out")


@pytest.mark.parametrize("track", ["", "../x", "x\n", "a b"])
def test_unsafe_track_id(tmp_path, track):
    with pytest.raises(ValidationError, match="Unsafe track ID"):
        skipped(tmp_path / "absent", track, [1], 10, 0, tmp_path / "out")
