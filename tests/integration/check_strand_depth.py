"""Independent basewise oracle and actual Nextflow invocation checks for STRAND_DEPTH."""
import csv
import gzip
import json
import shlex
import sys
from pathlib import Path


def values(path, lengths, *, complete=False):
    """Read fixture-sized depth arrays, defaulting wholly absent contigs to zero."""
    result = {name: [0] * length for name, length in lengths.items()}
    ends = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for row in stream:
            name, first, last, depth = row.split()
            first, last = int(first), int(last)
            assert first == ends.get(name, 0) and first < last <= lengths[name], (path, row)
            # bwToBedGraph may serialize integral depths as decimals.
            try:
                value = int(depth)
            except ValueError:
                value = int(float(depth))
                assert value == float(depth), (path, row)
            result[name][first:last] = [value] * (last - first)
            ends[name] = last
    assert all(ends[name] == lengths[name] for name in ends), (path, ends)
    assert not complete or ends.keys() == lengths.keys(), (path, ends.keys())
    return result


def compare(fai, total, plus, minus, oracle, library, limitations=None):
    lengths = {fields[0]: int(fields[1]) for fields in map(str.split, fai.read_text().splitlines())}
    u, p, n, f, r = [values(path, lengths, complete=path in (plus, minus)) for path in (
        total, plus, minus, oracle / "F.per-base.bed.gz", oracle / "R.per-base.bed.gz")]
    limitations = limitations or {}
    seen = set()
    for contig in lengths:
        for i, (uv, pv, nv, fv, rv) in enumerate(zip(u[contig], p[contig], n[contig], f[contig], r[contig]), 1):
            assert pv >= 0 and nv <= 0 and pv - nv == uv, (plus, contig, i, uv, pv, nv)
            signed = (pv, -nv) if library == "forward" else (-nv, pv)
            if (contig, i) in limitations:
                assert (*signed, fv, rv) == limitations[contig, i], (plus, contig, i, signed, fv, rv)
                seen.add((contig, i))
            else:
                assert signed == (fv, rv), f"{plus} {contig}:{i}: observed F,R={signed}; oracle={(fv, rv)}"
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
    methods = json.loads((repo / "bin/qa_strand_methods.json").read_text())
    layouts = dict(row.split() for row in (run / "panel/layouts.tsv").read_text().splitlines())
    mapped = {fields[0]: (int(fields[1]), int(fields[3]), fields[5])
              for fields in map(str.split, (run / "panel/singletons.sam").read_text().splitlines())}
    for name, flag, start in [("r2fwd_only", 137, 1001), ("r2rev_only", 153, 2001),
                              ("r1fwd_only", 73, 3001), ("r1rev_only", 89, 4001)]:
        assert mapped[name] == (flag, start, "100M"), mapped[name]
    for library in ("forward", "reverse"):
        tasks = workdirs(run, library)
        for track, layout in layouts.items():
            method, = [key for key, recipe in methods.items() if layout in recipe["layouts"]]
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


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
