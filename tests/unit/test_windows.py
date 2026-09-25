import pytest

from qa_common import ValidationError
from qa_windows import windows


def test_contigs_up_to_one_window_are_whole():
    assert windows([("a", 1), ("b", 99_999), ("c", 100_000)]) == [("a", 0, 1), ("b", 0, 99_999), ("c", 0, 100_000)]


def test_just_over_one_window():
    assert windows([("c", 100_001)]) == [("c", 0, 100_001)]


@pytest.mark.parametrize("length", [100_001, 109_999, 110_000, 110_001, 200_000, 234_567])
def test_every_100_kb_view_lies_inside_one_window(length):
    rows = windows([("x", length)])
    assert all(name == "x" and 0 <= start < end <= length for name, start, end in rows)
    views = list(range(0, length - 100_000 + 1, 997)) + [length - 100_000]
    for x in views:
        assert any(start <= x and x + 100_000 <= end for _, start, end in rows), (length, x)


def test_windows_follow_contig_order_and_names_are_untouched():
    rows = windows([("chr1:alt{1}", 50), ("b", 20)])
    assert [name for name, _, _ in rows] == ["chr1:alt{1}", "b"]


def test_rejects_an_empty_contig():
    with pytest.raises(ValidationError, match="has no bases"):
        windows([("z", 0)])
