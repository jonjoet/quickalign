"""Check coverage files, scores, overlays, publication and nested localization."""
import gzip
import json
import sys
from pathlib import Path

from check_bundles import BIGWIG_MAGIC, check_relocation, check_zip
from check_rerun import SCALED_STATES, product_dirs
from qa_bundle import OVERLAY_TRACK_ID, REFERENCE_TRACK_ID, STRANDED_OVERLAY_TRACK_ID, validate_bundle
from strand_bigwig import binary32, rows as bigwig_rows

MODES = ("none-off", "forward-off", "forward-add", "reverse-add", "reverse-replace", "reverse-off", "bwa-forward-add")
LAYOUTS = {"rep": "single", "rep.plus": "paired", "interleaved": "interleaved", "ont": "single"}
REF_GROUPS = {"mixed": list(LAYOUTS), "ont-only": ["ont"]}
FORWARD_ADD_ADD = "scaled-forward-add-add"
FORM_PRODUCTS = {
    "unstranded": ("coverage", ""),
    "stranded": ("coverage-stranded", "plus"),
    "unstranded_scaled": ("coverage-scaled", "scaled"),
    "stranded_scaled": ("coverage-stranded-scaled", "scaled/plus"),
}


def check_bundle(run, name, reference, track_ids):
    *_, direction, mode = name.split("-")
    aligner = "bwa-mem2" if name.startswith("bwa-") else "minimap2"
    bundle = run / name / "jbrowse" / f"{reference}.jbrowse"
    manifest = validate_bundle(bundle)
    assert [g["track_id"] for g in manifest["read_groups"]] == track_ids
    assert (manifest["run"]["strandedness"], manifest["run"]["stranded_coverage"],
            manifest["run"]["illumina_aligner"]) == (direction, mode, aligner)
    signed = mode != "off" and reference == "mixed"
    raw = not signed or mode == "add"
    wanted = {}
    if raw:
        wanted["unstranded"] = OVERLAY_TRACK_ID
    if signed:
        wanted["stranded"] = STRANDED_OVERLAY_TRACK_ID
    assert manifest["coverage_overlay_track_ids"] == wanted
    config = json.loads((bundle / "config.json").read_text())
    by_id = {t["trackId"]: t for t in config["tracks"]}
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == [
        REFERENCE_TRACK_ID, OVERLAY_TRACK_ID if raw else STRANDED_OVERLAY_TRACK_ID, track_ids[0]]
    files, names = [], []
    track_order = list(wanted.values())
    for track_id, group in zip(track_ids, manifest["read_groups"], strict=True):
        layout = LAYOUTS[track_id]
        visible_name = f"{track_id} ({layout})"
        expect_strand = signed and track_id != "ont"
        expect_raw = raw or track_id == "ont"
        assert set(group["coverage"]) == ({"unstranded"} if expect_raw else set()) | (
            {"stranded"} if expect_strand else set())
        track_order.append(track_id)
        if expect_raw:
            track_order.append(f"{track_id}:coverage")
        if expect_strand:
            track_order.append(f"{track_id}:coverage-stranded")
            strand_files = [f"coverage/{sign}/{track_id}.bw" for sign in ("plus", "minus")]
            strand_names = [f"{sign} {visible_name}" + " " * (len(visible_name) + 2) for sign in ("+", "−")]
            track = by_id[f"{track_id}:coverage-stranded"]
            adapters = track["adapter"]["subadapters"]
            assert [a["bigWigLocation"]["uri"] for a in adapters] == strand_files
            assert [a["name"] for a in adapters] == strand_names
            files.extend(strand_files)
            names.extend(strand_names)
        elif signed:
            files.append(f"coverage/{track_id}.bw")
            names.append(f"± {visible_name}" + " " * (len(visible_name) + 2))
        for path in group["files"]:
            if path.startswith("coverage/"):
                with (bundle / path).open("rb") as handle:
                    assert handle.read(4) == BIGWIG_MAGIC, (name, reference, path)
        if aligner == "minimap2":
            before = run / "none-off" / "jbrowse" / bundle.name
            relative = f"alignments/{track_id}.bam"
            assert (bundle / relative).read_bytes() == (before / relative).read_bytes()
            if expect_raw:
                relative = f"coverage/{track_id}.bw"
                assert (bundle / relative).read_bytes() == (before / relative).read_bytes()
    assert list(by_id) == track_order, (bundle, list(by_id), track_order)
    if signed:
        overlay = by_id[STRANDED_OVERLAY_TRACK_ID]
        assert overlay["type"] == "MultiQuantitativeTrack"
        assert overlay["displays"] == [{"type": "MultiLinearWiggleDisplay",
                                        "displayId": f"{STRANDED_OVERLAY_TRACK_ID}-MultiLinearWiggleDisplay",
                                        "defaultRendering": "multiline", "scaleType": "linear"}]
        adapters = overlay["adapter"]["subadapters"]
        assert [a["bigWigLocation"]["uri"] for a in adapters] == files
        assert [a["name"] for a in adapters] == names and len(set(names)) == len(names)
    check_zip(bundle)
    check_relocation(bundle, run / "relocated" / name)
    print(f"ok {name}/{reference}: manifest, config, bundle, ZIP and relocation")


def wig_path(directory, product, track):
    return directory / product / f"{track}.bw"


def wig_rows(path):
    return list(bigwig_rows(path, "plasmid"))


def at(path, base):
    return next(score for _, start, end, score in wig_rows(path) if start <= base - 1 < end)


def check_collisions(bundle):
    manifest = validate_bundle(bundle)
    assert [g["track_id"] for g in manifest["read_groups"]] == ["plus", "minus"]
    for group in manifest["read_groups"]:
        track = group["track_id"]
        assert group["coverage_scaling"]["n"] == 3
        for sign, depth in (("plus", 2), ("minus", -1)):
            raw = wig_path(bundle / "coverage", sign, track)
            scaled = wig_path(bundle / "coverage/scaled", sign, track)
            assert at(raw, 430) == depth, (raw, at(raw, 430), depth)
            expected = binary32(depth * 1_000_000 / 3)
            assert at(scaled, 430) == expected, (scaled, at(scaled, 430), expected)
        print(f"ok {track}: both raw and scaled signs at plasmid:430 match")


def check_add_add(run, name):
    out = run / name
    readback = run / "readback" / name
    counts = {(ref, track): int(n) for ref, track, n in
              (line.split("\t") for line in (readback / "qualifying.tsv").read_text().splitlines())}
    assert set(counts) == {(ref, track) for ref, tracks in REF_GROUPS.items() for track in tracks}
    for ref in REF_GROUPS:
        bundle = out / "jbrowse" / f"{ref}.jbrowse"
        for group in validate_bundle(bundle)["read_groups"]:
            track = group["track_id"]
            n = group["coverage_scaling"]["n"]
            assert n == counts[ref, track], (name, ref, track, n, counts[ref, track])
            for product in product_dirs(f"{ref}.{track}", "add", "off"):
                raw = wig_path(bundle / "coverage", product, track)
                scaled = wig_path(bundle / "coverage/scaled", product, track)
                expected = [(contig, start, end, binary32(int(depth) * 1_000_000 / n) if n else 0)
                            for contig, start, end, depth in wig_rows(raw)]
                assert wig_rows(scaled) == expected, (name, ref, track, product)
            print(f"ok {name}/{ref}/{track}: N={n} agrees with samtools and all scaled intervals match")
    sam = [line.split("\t") for line in (readback / "ont.sam").read_text().splitlines()]
    flags = [int(fields[1]) for fields in sam]
    observed = (len(flags), *(sum(not flag & mask for flag in flags) for mask in (2304, 4, 2308)))
    assert observed == (4, 3, 3, 2), (name, observed)
    assert [(r[0], r[2], int(r[3])) for r in sam if int(r[1]) & 2048] == [("chim", "plasmid", 4001)], sam
    coverage = out / "jbrowse/mixed.jbrowse/coverage"
    assert counts["mixed", "ont"] == 2
    assert (at(coverage / "ont.bw", 4001), at(coverage / "scaled/ont.bw", 4001)) == (1, 500_000)
    print(f"ok {name}/ont: BAM totals 4/3/3/2, N=2 and depth 1/500000 at supplementary block")


def check_scaled_bundle(run, name, state, ref, track_ids):
    direction, strand, scale = state.split("-")
    bundle = run / name / "jbrowse" / f"{ref}.jbrowse"
    manifest = validate_bundle(bundle)
    assert [g["track_id"] for g in manifest["read_groups"]] == track_ids
    assert (manifest["run"]["strandedness"], manifest["run"]["stranded_coverage"],
            manifest["run"]["scaled_coverage"]) == (direction, strand, scale)
    products = {track: product_dirs(f"{ref}.{track}", strand, scale) for track in track_ids}
    wanted = {form: f"overlay:{suffix}" for form, (suffix, product) in FORM_PRODUCTS.items()
              if (any if form.startswith("stranded") else all)(product in dirs for dirs in products.values())}
    assert manifest["coverage_overlay_track_ids"] == wanted
    config = json.loads((bundle / "config.json").read_text())
    by_id = {t["trackId"]: t for t in config["tracks"]}
    assert config["defaultSession"]["views"][0]["init"]["tracks"] == [
        REFERENCE_TRACK_ID, next(iter(wanted.values())), track_ids[0],
    ]
    expected_files = set()
    track_order = list(wanted.values())
    for group in manifest["read_groups"]:
        track = group["track_id"]
        forms = {form: suffix for form, (suffix, product) in FORM_PRODUCTS.items() if product in products[track]}
        assert group["coverage"].keys() == forms.keys()
        track_order.extend([track, *(f"{track}:{suffix}" for suffix in forms.values())])
        for product in products[track]:
            bw = wig_path(bundle / "coverage", product, track)
            expected_files.add(bw)
            display = run / name / "intermediates/display" / ref
            assert wig_path(display, product, track).read_bytes() == bw.read_bytes(), (name, ref, track, product)
            if product.startswith("scaled"):
                assert (display / product / f"{track}.bedgraph.gz").is_file()
                if direction == "forward" or product == "scaled":
                    baseline = run / FORWARD_ADD_ADD / "jbrowse" / bundle.name / "coverage"
                    assert bw.read_bytes() == wig_path(baseline, product, track).read_bytes(), (name, ref, track, product)
    assert list(by_id) == track_order, (name, ref, track_order)
    assert expected_files == {p for p in (bundle / "coverage").rglob("*") if p.is_file()}
    check_zip(bundle)
    check_relocation(bundle, run / "relocated" / name)
    print(f"ok {name}/{ref}: exact products, overlays, default view, intermediates, ZIP and relocation")


def check_scaled_flip(run):
    before = run / "scaled-forward-add-replace/intermediates/display/mixed/scaled"
    after = run / "scaled-reverse-add-replace/intermediates/display/mixed/scaled"

    def bedgraph(path):
        with gzip.open(path, "rt") as stream:
            return [(contig, int(start), int(end), float(score))
                    for contig, start, end, score in map(str.split, stream)]

    for track in ("rep", "rep.plus", "interleaved"):
        for sign, opposite in (("plus", "minus"), ("minus", "plus")):
            for suffix, read in (("bw", wig_rows), ("bedgraph.gz", bedgraph)):
                original = read(before / opposite / f"{track}.{suffix}")
                reversed_rows = read(after / sign / f"{track}.{suffix}")
                assert reversed_rows == [(c, start, end, -v) for c, start, end, v in original], (track, sign, suffix)
        assert at(before / "plus" / f"{track}.bw", 430) != -at(before / "minus" / f"{track}.bw", 430)
    print("ok reverse scaled coverage: both published signs and overwritten BigWig/bedGraph intermediates exchanged")


def check_reference_denominators(run):
    for ref, n, factor, scores in (("refA", 2, 500_000, {0, 500_000}), ("refC", 0, None, {0})):
        bundle = run / "scaled-multi/jbrowse" / f"{ref}.jbrowse"
        group = next(g for g in validate_bundle(bundle)["read_groups"] if g["track_id"] == "interleaved-reads")
        assert (group["coverage_scaling"]["n"], group["coverage_scaling"]["factor"]) == (n, factor)
        lengths = {fields[0]: int(fields[1]) for fields in
                   map(str.split, (bundle / "reference/assembly.fasta.fai").read_text().splitlines())}
        ends, observed = {}, set()
        readback = run / "readback/scaled-multi" / f"{ref}.interleaved-reads.bg"
        for contig, start, end, score in map(str.split, readback.read_text().splitlines()):
            assert int(start) == ends.get(contig, 0) and int(start) < int(end) <= lengths[contig], (ref, contig)
            ends[contig] = int(end)
            observed.add(float(score))
        assert ends == lengths and observed == scores, (ref, ends, observed)
        print(f"ok reads.csv/{ref}/interleaved-reads: N={n}, factor={factor}, full-contig score readback {sorted(observed)}")


def check_supplied_factors(run):
    labels = {"rep": 0.0412, "rep.plus": 1.25, "interleaved": 2.5, "ont": 0.125}
    unit = "depth × supplied scale factor"
    for name in ("factor-label", "factor-reference"):
        for ref, tracks in REF_GROUPS.items():
            bundle = run / name / "jbrowse" / f"{ref}.jbrowse"
            manifest = validate_bundle(bundle)
            assert [group["track_id"] for group in manifest["read_groups"]] == tracks
            expected_titles = {tid for form, tid in manifest["coverage_overlay_track_ids"].items()
                               if form.endswith("_scaled")}
            expected_scaled_paths = set()
            for group in manifest["read_groups"]:
                track = group["track_id"]
                factor = labels[track]
                if name == "factor-reference":
                    factor = 0.05 if track == "rep" else 0.25 if ref == "ont-only" else factor
                record = group["coverage_scaling"]
                assert (record["source"], record["factor"], record["unit"]) == ("supplied", factor, unit)
                assert set(record) == {"source", "factor", "unit", "method"}
                expected_titles.update(record["track_id"] for form, record in group["coverage"].items()
                                       if form.endswith("_scaled"))
                for product in product_dirs(f"{ref}.{track}", "replace", "off"):
                    raw = wig_path(bundle / "coverage", product, track)
                    scaled = wig_path(bundle / "coverage/scaled", product, track)
                    expected_scaled_paths.add(scaled)
                    rows = wig_rows(raw)
                    assert rows and all(depth.is_integer() for _, _, _, depth in rows), raw
                    expected = [(c, start, end, binary32(int(depth) * factor)) for c, start, end, depth in rows]
                    assert wig_rows(scaled) == expected, (name, ref, track, product)
            assert expected_scaled_paths == set((bundle / "coverage/scaled").rglob("*.bw"))
            config = json.loads((bundle / "config.json").read_text())
            assert {t["trackId"] for t in config["tracks"] if t["name"].endswith(unit)} == expected_titles
            assert all("depth per million mapped reads" not in t["name"] for t in config["tracks"])
            print(f"ok {name}/{ref}: supplied factors, titles and all scaled intervals")


def main(run):
    for mode in MODES:
        for reference, tracks in REF_GROUPS.items():
            check_bundle(run, mode, reference, tracks)
    summary = "summary/mapping_summary.tsv"
    original = (run / "none-off" / summary).read_bytes()
    for state in SCALED_STATES:
        name = f"scaled-{state}"
        for ref, tracks in REF_GROUPS.items():
            check_scaled_bundle(run, name, state, ref, tracks)
        assert (run / name / summary).read_bytes() == original, name
    for name in (FORWARD_ADD_ADD, "bwa-forward-add-add"):
        check_add_add(run, name)
    assert (run / "bwa-forward-add-add" / summary).read_bytes() == (run / "bwa-forward-add" / summary).read_bytes()
    print("ok legacy mapping summaries: byte-identical with scaling off and on for both aligners")
    check_scaled_flip(run)
    check_collisions(run / "collisions/jbrowse/plasmid.jbrowse")
    check_reference_denominators(run)
    check_supplied_factors(run)


if __name__ == "__main__":
    if sys.argv[1] == "--collisions":
        check_collisions(Path(sys.argv[2]))
    elif sys.argv[1] == "--add-add":
        check_add_add(Path(sys.argv[2]), sys.argv[3])
    else:
        main(Path(sys.argv[1]))
