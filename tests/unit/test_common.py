import pytest

from qa_common import WINDOW_BP, WINDOW_STEP_BP, level_tag, safe_id, track_ids


@pytest.mark.parametrize("label, expected", [
    ("Short reads", "short-reads"),
    ("Paired 'lane' $1 (O'Brien)", "paired-lane-1-o-brien"),
    ("Long reads, ONT", "long-reads-ont"),
    ("  ..--  ", "track"),
    (" Ünïcode reads", "n-code-reads"),
])
def test_safe_id_matches_old_slug_rule(label, expected):
    assert safe_id(label) == expected


def test_track_ids_suffix_collisions_in_input_order():
    assert track_ids(["A b", "a-b", "A_b", "a b"]) == ["a-b", "a-b-2", "a_b", "a-b-3"]


def test_track_ids_never_allocate_the_annotation_track_id():
    # quickalign 0.1.0 gave "Annotation" the ID "annotation", duplicating the annotation track.
    assert track_ids(["Overlay!", "Overlay-2", "overlay"]) == ["overlay-2", "overlay-2-2", "overlay-3"]
    assert track_ids(["Annotation", "Annotation-2", "annotation"]) == ["annotation-2", "annotation-2-2", "annotation-3"]


@pytest.mark.parametrize("target, tag", [
    (1, "1"), (40, "40"), (999, "999"), (1000, "1k"), (1500, "1500"), (500_000, "500k"),
    (1_000_000, "1M"), (1_100_000, "1100k"), (1_200_000, "1200k"), (2_500_000, "2500k"), (12_300_000, "12300k"),
    (1_250_000, "1250k"), (2_000_000, "2M"), (999_999_999_999, "999999999999"),
])
def test_level_tag(target, tag):
    assert level_tag(target) == tag


def test_level_tags_are_one_to_one():
    targets = list(range(1, 3000)) + [n * 1000 for n in range(1, 5000)] + [n * 100_000 for n in range(1, 500)]
    tags = [level_tag(t) for t in set(targets)]
    assert len(tags) == len(set(tags))


def test_level_tags_never_contain_a_dot():
    # "<track>.<tag>" names split at the last dot only if no tag has one (review finding 1).
    targets = list(range(1, 3000)) + [n * 1000 for n in range(1, 5000)] + [n * 100_000 for n in range(1, 500)]
    assert [level_tag(t) for t in targets if "." in level_tag(t)] == []


def test_track_and_tag_file_names_are_unique():
    # Track IDs may contain dots: "rep" at 1200000 and "rep.1" at 2000000 must not share a file name.
    pairs = [(track, target) for track in ["rep", "rep.1", "a.1k", "a"] for target in [1000, 1_200_000, 2_000_000, 2_500_000]]
    names = [f"{track}.{level_tag(target)}" for track, target in pairs]
    assert len(names) == len(set(names)), sorted(names)


def test_window_constants():
    assert (WINDOW_BP, WINDOW_STEP_BP) == (100_000, 10_000)
