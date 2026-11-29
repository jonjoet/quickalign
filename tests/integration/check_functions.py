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
PALETTE = [
    ["#458bfe", "#003482", "#236ade", "#024cb7"],
    ["#959609", "#3d3d01", "#767700", "#595901"],
    ["#06625f", "#02a49e", "#05837e", "#014441"],
    ["#7525a1", "#b267e4", "#9347c2", "#56017c"],
    ["#7e4503", "#d07502", "#a65c03", "#592e00"],
    ["#d757b3", "#680052", "#b43694", "#930975"],
    ["#06a96f", "#02472c", "#028758", "#056641"],
    ["#c82d40", "#720119", "#ec515d", "#a10128"],
]


def load(run, name):
    return json.loads((run / f"{name}.json").read_text())


def check_grouped_overlays(plan):
    assert all(set(group) == GROUP_KEYS for group in plan["groups"])
    assert all(set(ref) == REFERENCE_KEYS for ref in plan["references"])
    assert plan["groups"][0]["label"] == " \u00a0Member, 1 1\u202f "
    projection = plan["grouped_overlays"]
    assert list(projection) == ["refA", "refB", "refC"]
    members = [
        {"track_id": f"member-{row + 1}-{column + 1}", "group": f"Group  {row + 1}",
         "color": PALETTE[row % 8][column % 4]}
        for column in range(5) for row in range(9) if (row, column) != (0, 4)
    ]
    narrow = {"track_id": "member-1-3", "group": "Group  2", "color": "#3d3d01"}
    assert projection["refA"] == [
        {"name": "Zulu, all", "members": members},
        {"name": "Alpha", "members": [members[1]]},
        {"name": "Narrow", "members": [narrow]},
    ]
    assert projection["refB"] == [
        {"name": "Zulu, all", "members": [member for member in members if member["track_id"].endswith("-5")]},
    ]
    assert projection["refC"] == [
        {"name": "Zulu, all", "members": [member for member in members
                                         if member["track_id"].endswith(("-3", "-5"))]},
        {"name": "Narrow", "members": [narrow]},
    ]
    colors = {member["color"] for member in projection["refA"][0]["members"]}
    assert len(colors) == 32
    for color in colors:
        rgb = [int(color[i:i + 2], 16) / 255 for i in (1, 3, 5)]
        linear = [value / 12.92 if value <= 0.04045 else ((value + 0.055) / 1.055) ** 2.4 for value in rgb]
        luminance = sum(weight * value for weight, value in zip((0.2126, 0.7152, 0.0722), linear))
        assert 1.05 / (luminance + 0.05) >= 3, color


def main(run_dir):
    run = Path(run_dir)
    labels = (run / "labels.txt").read_text(encoding="utf-8").splitlines()
    parity = load(run, "parity")
    assert parity["track_ids"] == track_ids(labels), (parity["track_ids"], track_ids(labels))

    multi = load(run, "multi")
    assert multi["scale_factors"] is None
    labels_factors = dict(zip(IDS, (1e-12, 0.0412, 1e12, 0.125), strict=True))
    for name, policy, factors in (
        ("factors-label", {"strandedness": "forward", "stranded_coverage": "replace", "scaled_coverage": "replace"},
         {"refA": labels_factors, "refB": {IDS[3]: 0.125}, "refC": {tid: labels_factors[tid] for tid in IDS[:3]}}),
        ("factors-reference", {"strandedness": "none", "stranded_coverage": "off", "scaled_coverage": "add"},
         {"refA": labels_factors, "refB": {IDS[3]: 0.25}, "refC": dict(zip(IDS[:3], (0.5, 0.75, 1), strict=True))}),
    ):
        plan = load(run, name)
        assert plan["coverage"] == policy
        assert plan["scale_factors"] == factors
        for key in ("groups", "references", "assignments", "track_order"):
            assert plan[key] == multi[key]
    assert multi["grouped_overlays"] == {"refA": [], "refB": [], "refC": []}
    check_grouped_overlays(load(run, "palette"))
    assert multi["coverage"] == {"strandedness": "none", "stranded_coverage": "off", "scaled_coverage": "off"}
    for direction in ("forward", "reverse"):
        for mode in ("off", "add", "replace"):
            coverage_run = json.loads((run / f"{direction}-{mode}.json").read_text())
            assert coverage_run.pop("coverage") == {
                "strandedness": direction, "stranded_coverage": mode, "scaled_coverage": mode,
            }
            assert coverage_run == {key: value for key, value in multi.items() if key != "coverage"}
    assert load(run, "scaled-cli") == {**multi, "coverage": {**multi["coverage"], "scaled_coverage": "replace"}}
    for name, direction, strand, scale in (
        ("preset-none", "none", "off", "replace"),
        ("preset-forward", "forward", "replace", "replace"),
        ("preset-reverse", "reverse", "replace", "replace"),
        ("preset-false", "none", "off", "off"),
        ("preset-file", "reverse", "off", "off"),
        ("preset-cli", "forward", "add", "replace"),
        ("preset-strand-only", "forward", "add", "replace"),
        ("preset-scale-only", "forward", "replace", "off"),
        ("preset-profile", "reverse", "off", "add"),
    ):
        actual = load(run, name)["coverage"]
        assert actual == {
            "strandedness": direction, "stranded_coverage": strand, "scaled_coverage": scale,
        }, (name, actual)
    assert load(run, "preset-cli")["display"]["skip_display_tracks"] is True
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
    # minimap2 is the default Illumina aligner, so no reference needs a BWA-MEM2 index.
    assert bundles == [
        ("refA", "fixture_refA", 0, True, False, 4),
        ("refB", "fixture_refB", 1, True, False, 1),
        ("refC", "fixture_refC", 2, False, False, 3),
    ], bundles
    # --illumina_aligner bwa-mem2 indexes the references that receive Illumina reads (not Nanopore-only refB)
    # and changes nothing a process hashes.
    bwa = load(run, "bwa")
    assert [(b["id"], b["needs_bwa"]) for b in bwa["bundles"]] == [("refA", True), ("refB", False), ("refC", True)]
    assert [{k: v for k, v in b.items() if k != "needs_bwa"} for b in bwa["bundles"]] == \
        [{k: v for k, v in b.items() if k != "needs_bwa"} for b in multi["bundles"]]
    assert (bwa["references"], bwa["groups"], bwa["assignments"]) == \
        (multi["references"], multi["groups"], multi["assignments"])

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
    assert tags["display"] == {"targets": [500000, 1000000], "ceiling": 2500000, "seed": 42,
                               "skip_display_tracks": False}, tags["display"]
    assert load(run, "display_yaml")["display"] == {"targets": [2000000, 1000000], "ceiling": 3000000, "seed": 7,
                                                    "skip_display_tracks": False}
    # A YAML boolean, a bare flag and the string 'false' (which Groovy would treat as true).
    assert [load(run, name)["display"]["skip_display_tracks"] for name in ("skip_yaml", "skip_bare", "skip_false")] == \
        [True, True, False]
    print("check_functions: OK")


if __name__ == "__main__":
    main(sys.argv[1])
