import pytest

from qa_common import safe_id, track_ids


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
    assert track_ids(["Annotation", "Annotation-2", "annotation"]) == ["annotation-2", "annotation-2-2", "annotation-3"]
