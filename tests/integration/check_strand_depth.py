"""Independent basewise oracle and actual Nextflow invocation checks for STRAND_DEPTH."""
import csv
import gzip
import json
import shlex
import sys
from pathlib import Path


from strand_bigwig import binary32, rows as bigwig_rows


def text_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for row in stream:
            name, first, last, depth = row.split()
            yield name, int(first), int(last), int(depth)


def values(path, lengths, *, complete=False):
    """Read fixture-sized depth arrays, defaulting wholly absent contigs to zero."""
    result = {name: [0] * length for name, length in lengths.items()}
    ends = {}
    if path.suffix == ".bw":
        contig, = lengths
        rows = bigwig_rows(path, contig)
    else:
        rows = text_rows(path)
    for name, first, last, depth in rows:
        assert first == ends.get(name, 0) and first < last <= lengths[name], (path, name, first, last)
        assert int(depth) == depth, (path, name, first, last, depth)
        result[name][first:last] = [int(depth)] * (last - first)
        ends[name] = last
    assert all(ends[name] == lengths[name] for name in ends), (path, ends)
    assert not complete or ends.keys() == lengths.keys(), (path, ends.keys())
    return result


def compare(fai, total, plus, minus, oracle, library, limitations=None, *, raw_bigwig=None):
    lengths = {fields[0]: int(fields[1]) for fields in map(str.split, fai.read_text().splitlines())}
    u, p, n, f, r = [values(path, lengths, complete=path in (plus, minus)) for path in (
        total, plus, minus, oracle / "F.per-base.bed.gz", oracle / "R.per-base.bed.gz")]
    published = plus.suffix == ".bw"
    raw = values(raw_bigwig, lengths, complete=True) if raw_bigwig else None
    limitations = limitations or {}
    seen = set()
    for contig in lengths:
        for i, (uv, pv, nv, fv, rv) in enumerate(zip(u[contig], p[contig], n[contig], f[contig], r[contig]), 1):
            assert pv >= 0 and nv <= 0, (plus, contig, i, pv, nv)
            if not published or uv <= 2**24:
                assert pv - nv == uv, (plus, contig, i, uv, pv, nv)
            signed = (pv, -nv) if library == "forward" else (-nv, pv)
            if (contig, i) in limitations:
                assert (*signed, fv, rv) == limitations[contig, i], (plus, contig, i, signed, fv, rv)
                seen.add((contig, i))
            else:
                assert fv + rv == uv, (total, contig, i, uv, fv, rv)
                expected = (binary32(fv), binary32(rv)) if published and uv > 2**24 else (fv, rv)
                assert signed == expected, f"{plus} {contig}:{i}: observed F,R={signed}; oracle={expected}"
            if raw is not None:
                assert raw[contig][i - 1] == binary32(uv), (raw_bigwig, contig, i, uv)
    assert seen == limitations.keys()
    return p, n


def workdirs(run, library):
    tasks = {}
    for row in csv.DictReader((run / f"{library}.tsv").open(), delimiter="\t"):
        stage, tag = row["name"].split(" (")
        tag = tag.removesuffix(")")
        assert row["status"] == "COMPLETED", row
        task, = (run / "work").glob(row["hash"] + "*")
        tasks[stage.split(":")[-1], tag] = task
    return tasks


def commands(path):
    return [shlex.split(line)[1:] for line in (path / ".command.sh").read_text().splitlines()
            if line.startswith("mosdepth ")]


def main(repo, run):
    method_ids = {"single": "mosdepth-orientation-v1", "paired": "mosdepth-subtraction-v1",
                  "interleaved": "mosdepth-subtraction-v1"}
    layouts = dict(row.split() for row in (run / "panel/layouts.tsv").read_text().splitlines())
    mapped = {fields[0]: (int(fields[1]), int(fields[3]), fields[5])
              for fields in map(str.split, (run / "panel/singletons.sam").read_text().splitlines())}
    for name, flag, start in [("r2fwd_only", 137, 1001), ("r2rev_only", 153, 2001),
                              ("r1fwd_only", 73, 3001), ("r1rev_only", 89, 4001)]:
        assert mapped[name] == (flag, start, "100M"), mapped[name]
    for library in ("forward", "reverse"):
        tasks = workdirs(run, library)
        methods_path = (repo / "bin" if library == "forward" else run / "readable-recipes") / "qa_strand_methods.json"
        methods = json.loads(methods_path.read_text())
        if library == "reverse":
            assert next(iter(methods)) == "legacy-paired" and "paired" in methods["legacy-paired"]["layouts"]
        for track, layout in layouts.items():
            method = method_ids[layout]
            recipe = methods[method]
            total = tasks["MOSDEPTH", track]
            scan = tasks["MOSDEPTH_STRAND_PASSES", track]
            merge = tasks["MERGE_STRAND_DEPTH", track]
            flags, = commands(total)
            assert flags[flags.index("--flag") + 1] == str(recipe["total_exclude"])
            threads = flags[flags.index("--threads") + 1]
            assert commands(scan) == [
                ([] if row["include"] is None else ["-i", str(row["include"])])
                + ["-F", str(row["exclude"]), "--threads", threads, row["name"], f"{track}.bam"]
                for row in recipe["passes"]
            ]
            assert f"--method '{method}'" in (merge / ".command.sh").read_text()
            total_path = total / f"{track}.per-base.bed.gz"
            limitations = None
            if track == "assumptions":
                limitations = {("collision", 10): (2, 0, 1, 1)}
                limitations.update({("collision", i): (2, 1, 1, 1) for i in range(11, 15)})
                limitations.update({("contradiction", i): (1, 0, 1, 1) for i in range(10, 15)})
            p, n = compare(run / f"panel/{track}.fai", total_path,
                           merge / "plus.bedgraph.gz", merge / "minus.bedgraph.gz",
                           run / f"oracle/{track}", library, limitations)
            checks = {
                "x2": [("FR", 10, 1, 0), ("RF", 10, 0, 1), ("FF", 10, 1, 1), ("RR", 10, 1, 1),
                       ("properFF", 17, 0, 0), ("properRR", 17, 0, 0), ("D_left", 11, 1, 0),
                       ("R1_mapped", 5, 1, 0), ("R1rev_mapped", 5, 0, 1),
                       ("R2_mapped", 5, 0, 1), ("R2rev_mapped", 5, 1, 0),
                       ("supplementary", 55, 0, 1), ("tieFR1", 10, 1, 0), ("tieFR2", 10, 1, 0),
                       ("tieRF1", 10, 0, 1), ("tieRF2", 10, 0, 1)],
                "schematic": [("ex", 13, 1, 2)],
                "single": [("single", 6, 1, 0), ("single", 12, 1, 1), ("single", 17, 0, 1)],
                "zero": [("z", 10, 0, 0)],
            }
            for contig, pos, f, r in checks.get(track, []):
                expected = (f, -r) if library == "forward" else (r, -f)
                assert (p[contig][pos - 1], n[contig][pos - 1]) == expected, (track, contig, pos, expected)
            if track == "singletons":
                for start, f, r in [(1001, 0, 1), (2001, 1, 0), (3001, 1, 0), (4001, 0, 1)]:
                    pos, neg = (f, -r) if library == "forward" else (r, -f)
                    assert p["plasmid"][start - 1:start + 99] == [pos] * 100
                    assert n["plasmid"][start - 1:start + 99] == [neg] * 100
            if track == "x2":
                assert (merge / "total/x2.per-base.bed.gz").resolve() == total_path.resolve()
                assert (merge / "passes/x2.per-base.bed.gz").resolve() == (scan / "x2.per-base.bed.gz").resolve()
                assert gzip.open(merge / "total/x2.per-base.bed.gz").read() != gzip.open(
                    merge / "passes/x2.per-base.bed.gz").read()
            print(f"ok {library} {track}: {method}, signed depths and total")


def published(run):
    from check_rerun import SCALED_STATES, SEAM_PREFIX, SIGNED, read_trace

    names = ("none-off", "forward-off", "forward-add", "reverse-add", "reverse-replace", "reverse-off",
             "bwa-forward-add", "scaled-forward-add-add", "bwa-forward-add-add")
    for name in names:
        path = run / name / "pipeline_info" / f"execution_trace_{name}.txt"
        tasks = {}
        for qualified, tag, status, _ in read_trace(path):
            if qualified.startswith(SEAM_PREFIX):
                key = qualified.removeprefix(SEAM_PREFIX), tag
                assert key not in tasks, (name, key)
                tasks[key] = status
        expected = {}
        if not name.endswith("-off"):
            add_add = name.endswith("-add-add")
            for tag in SIGNED:
                expected["MOSDEPTH_STRAND_PASSES", tag] = (
                    "CACHED" if name.startswith("reverse-") or add_add else "COMPLETED")
                expected["MERGE_STRAND_DEPTH", tag] = (
                    "CACHED" if name == "reverse-replace" or add_add else "COMPLETED")
        assert tasks == expected, (name, tasks, expected)
        if not expected:
            continue
        out = run / name
        bundle = out / "jbrowse/mixed.jbrowse"
        fai = bundle / "reference/assembly.fasta.fai"
        depth = run / "readback" / name
        library = "reverse" if name.startswith("reverse-") else "forward"
        for tag in sorted(SIGNED):
            track = tag.removeprefix("mixed.")
            total = out / "intermediates/display/mixed" / f"{track}.per-base.bed.gz"
            coverage = bundle / "coverage"
            raw_bw = coverage / f"{track}.bw" if name.endswith("-add") else None
            p, n = compare(fai, total, coverage / f"plus/{track}.bw", coverage / f"minus/{track}.bw",
                           depth / "oracle" / track, library, raw_bigwig=raw_bw)
            assert p["plasmid"][429] > 0 and n["plasmid"][429] < 0, (name, track, "plasmid:430")
            for sign in ("plus", "minus"):
                actual = out / "intermediates/display/mixed" / sign / f"{track}.bw"
                assert actual.read_bytes() == (coverage / sign / f"{track}.bw").read_bytes(), (name, track, sign)
            print(f"ok {name}/{track}: published signs, split-BAM oracle and original mosdepth total")

    lengths = {fields[0]: int(fields[1]) for fields in map(str.split, fai.read_text().splitlines())}
    display_dir = "intermediates/display/mixed"
    before_dir = run / "forward-add" / display_dir
    after_dir = run / "reverse-add" / display_dir
    for tag in sorted(SIGNED):
        track = tag.removeprefix("mixed.")
        for first, second in (("plus", "minus"), ("minus", "plus")):
            before = values(before_dir / f"{first}/{track}.bw", lengths)
            after = values(after_dir / f"{second}/{track}.bw", lengths)
            assert after == {contig: [-value for value in row] for contig, row in before.items()}, (track, first)
        plus = values(before_dir / f"plus/{track}.bw", lengths)
        minus = values(before_dir / f"minus/{track}.bw", lengths)
        assert plus["plasmid"][429] != -minus["plasmid"][429], (track, "plasmid:430 must be asymmetric")
    print("ok sense flip: published signed intermediates were overwritten with exchanged magnitudes")

    scanned = False
    merged = set()
    for state in SCALED_STATES:
        name = f"scaled-{state}"
        direction, strand, _scale = state.split("-")
        trace = run / name / "pipeline_info" / f"execution_trace_{name}.txt"
        tasks = [(qualified.removeprefix(SEAM_PREFIX), tag, status)
                 for qualified, tag, status, _ in read_trace(trace) if qualified.startswith(SEAM_PREFIX)]
        wanted = []
        if strand != "off":
            for tag in SIGNED:
                wanted.append(("MOSDEPTH_STRAND_PASSES", tag, "CACHED" if scanned else "COMPLETED"))
                wanted.append(("MERGE_STRAND_DEPTH", tag, "CACHED" if direction in merged else "COMPLETED"))
            scanned = True
            merged.add(direction)
        assert sorted(tasks) == sorted(wanted), (name, tasks, wanted)
        print(f"ok {name}: strand scans and signed merge cache statuses")


def precision(directory):
    expected = {
        "raw": [16777215, 16777216, 16777218],
        "plus": [16777214, 16777215, 16777216],
        "minus": [-1, -1, -1],
    }
    for role, scores in expected.items():
        actual = values(directory / f"{role}.bw", {"c": 3}, complete=True)["c"]
        assert actual == scores, (role, actual, scores)
        print(f"{role}: {actual}")
    assert [p - n for p, n in zip(expected["plus"], expected["minus"], strict=True)] == [
        16777215, 16777216, 16777217
    ]
    print("ok BigWig binary32: exact through 2^24, rounded 16,777,217 to 16,777,216")


if __name__ == "__main__":
    if sys.argv[1] == "--published":
        published(Path(sys.argv[2]))
    elif sys.argv[1] == "--precision":
        precision(Path(sys.argv[2]))
    else:
        main(*map(Path, sys.argv[1:]))
