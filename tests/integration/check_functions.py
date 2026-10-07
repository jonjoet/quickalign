#!/usr/bin/env python3
"""Compare the Groovy planner's output with the rules it must implement."""
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "bin"))
from qa_common import track_ids  # noqa: E402

FIX = REPO / "tests" / "fixtures"
IDS = ["short-reads", "paired-lane-1-o-brien", "interleaved-reads", "long-reads-ont"]
GROUP_KEYS = {"id", "track_id", "label", "technology", "layout", "read_names", "reads"}
REFERENCE_KEYS = {"id", "fasta_name", "gff_name", "has_gff", "fasta", "gff"}


def load(run, name):
    return json.loads((run / f"{name}.json").read_text())


def main(run_dir):
    run = Path(run_dir)
    labels = (run / "labels.txt").read_text(encoding="utf-8").splitlines()
    parity = load(run, "parity")
    assert parity["track_ids"] == track_ids(labels), (parity["track_ids"], track_ids(labels))

    multi = load(run, "multi")
    assert [g["track_id"] for g in multi["groups"]] == IDS
    # Process inputs carry only per-task facts, so assignment changes do not invalidate cached tasks.
    assert all(set(g) == GROUP_KEYS for g in multi["groups"]), [sorted(g) for g in multi["groups"]]
    assert all(set(r) == REFERENCE_KEYS for r in multi["references"]), [sorted(r) for r in multi["references"]]
    assert multi["track_order"] == {tid: i for i, tid in enumerate(IDS)}
    assert multi["assignments"] == [[IDS[0], "refA"], [IDS[0], "refC"], [IDS[1], "refA"], [IDS[1], "refC"],
                                    [IDS[2], "refA"], [IDS[2], "refC"], [IDS[3], "refA"], [IDS[3], "refB"]]
    paired = multi["groups"][1]
    assert paired["label"] == "Paired 'lane' $1 (O'Brien)"
    assert paired["reads"] == [str(FIX / "mates1/pair.fastq"), str(FIX / "mates2/pair.fastq")]
    assert paired["read_names"] == ["pair.fastq", "pair.fastq"]
    assert multi["groups"][3]["label"] == "Long reads, ONT"
    assert multi["ordered"] == IDS, "orderedTracks must restore samplesheet order from shuffled input"
    refs = [(r["id"], r["fasta_name"], r["has_gff"], r["gff"] is not None) for r in multi["references"]]
    assert refs == [("refA", "refA.fasta", True, True), ("refB", "assembly.fasta", True, True),
                    ("refC", "refC.fasta", False, False)], refs
    assert multi["references"][2]["gff_name"] is None
    bundles = [(b["id"], b["prefix"], b["order"], b["has_gff"], b["needs_bwa"], b["n_tracks"]) for b in multi["bundles"]]
    assert bundles == [
        ("refA", "fixture_refA", 0, True, True, 4),
        ("refB", "fixture_refB", 1, True, False, 1),
        ("refC", "fixture_refC", 2, False, True, 3),
    ], bundles

    # reads-reduced.csv drops (Long reads, refA) and the run is renamed: only bundle metadata may change.
    reduced = load(run, "reduced")
    assert reduced["references"] == multi["references"]
    assert reduced["groups"] == multi["groups"]
    assert [(b["prefix"], b["n_tracks"]) for b in reduced["bundles"]] == [("other_refA", 3), ("other_refB", 1), ("other_refC", 3)]
    assert [IDS[3], "refA"] not in reduced["assignments"]

    single = load(run, "single")
    assert [(r["id"], r["has_gff"]) for r in single["references"]] == [("refa", True)]
    assert [(b["prefix"], b["n_tracks"]) for b in single["bundles"]] == [("refa", 4)]
    assert [g["track_id"] for g in single["groups"]] == IDS
    assert single["assignments"] == [[tid, "refa"] for tid in IDS]

    nogff = load(run, "nogff")
    assert [(r["id"], r["has_gff"], r["gff"]) for r in nogff["references"]] == [("refc", False, None)]

    crlf = load(run, "crlf")
    assert [g["label"] for g in crlf["groups"]] == ["Short reads", "Long reads"]
    assert crlf["groups"][0]["reads"][0].endswith("r[1].fastq")

    from qa_common import level_tag  # noqa: E402
    tags = load(run, "tags")
    targets = [1, 40, 999, 1000, 1500, 500000, 1000000, 1100000, 2500000, 12300000, 1250000, 999999999999]
    assert tags["level_tags"] == [level_tag(t) for t in targets], tags["level_tags"]
    assert tags["display"] == {"targets": [500000, 1000000], "ceiling": 2500000, "seed": 42, "skip_display_tracks": False}, tags["display"]
    assert load(run, "display_yaml")["display"] == {"targets": [2000000, 1000000], "ceiling": 3000000, "seed": 7, "skip_display_tracks": False}
    default = parity['mixed']
    assert set(default) == {'enabled', 'caller', 'composition'} and default['enabled'] is False
    caller = dict(min_mapping_quality=20, min_base_quality=20, exclude_flags=1796, use_best_n_alleles=0,
                  haplotype_length=3, min_depth=20, min_alt_count=5, min_alt_strand=0, mode='pooled-continuous',
                  min_alt_fraction='0.05', coverage_limit=None, overlap_policy='freebayes_native', read_group_policy='track_id')
    composition = dict(min_mapping_quality=20, min_base_quality=20, exclude_flags=1796, max_depth_argument=0,
                       baq=False, count_orphans=True, reverse_del=True, overlap_policy='htslib_1.22.1_proper_pair_adjustment',
                       positions='all_reference_positions', fraction_denominator='acgt_depth')
    assert default['caller'] == caller and default['composition'] == composition
    for raw, expected in [('0.0500','0.05'),('.05','0.05'),('5e-2','0.05'),('1.0E-5','0.00001'),('1','1'),('0.000000000001','0.000000000001')]:
        assert load(run, 'fraction-'+raw)['mixed']['caller']['min_alt_fraction'] == expected
    yaml = load(run, 'mixed_yaml')
    assert yaml['mixed']['enabled'] is True and yaml['display']['skip_display_tracks'] is True
    assert yaml['mixed']['caller']['min_alt_fraction'] == '0.05'
    overridden = load(run, 'mixed_overrides')['mixed']
    assert overridden['caller'] == caller | dict(min_mapping_quality=21, min_base_quality=22, min_depth=35, min_alt_count=9, min_alt_strand=2)
    assert overridden['composition'] == composition | dict(min_mapping_quality=21, min_base_quality=22)
    print("check_functions: OK (typed complete mixed policies, canonical fractions and existing planner)")


if __name__ == "__main__":
    main(sys.argv[1])
