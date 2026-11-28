#!/usr/bin/env python3
"""tests/mapper.sh: check one run of the truth panel (tests/lib/make_mapper_panel.py) record by record.

minimap2 (default): every BAM holds exactly the panel's reads, each primary, mapped and at its true position,
with the flags its layout implies, its read group on every record, and the expected aligner command in @PG.
bwa-mem2 (resumed from the minimap2 run): BWA-MEM2 indexed and aligned the Illumina groups and nothing upstream
of alignment or on the Nanopore route re-ran; the panel must still show that build's known misplacement, forward
reads starting at bases 2-11 reported at position 1, which proves the panel can detect it."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

from fixture_expectations import REPO

sys.path.insert(0, str(REPO / "bin"))
from qa_bundle import validate_bundle  # noqa: E402

ILLUMINA = ("single", "paired", "interleaved")
TRACKS = (*ILLUMINA, "ont")
MINIMAP2_COMMANDS = {"single": "minimap2 -ax sr -B4 --frag=no -t ", "paired": "minimap2 -ax sr -B4 -t ",
                     "interleaved": "minimap2 -ax sr -B4 -t ", "ont": "minimap2 -ax map-ont -t "}
PRESETS = {"minimap2": "minimap2 sr -B4", "bwa-mem2": "bwa-mem2 mem"}
MISPLACED_STARTS = range(2, 12)   # true starts the pinned BWA-MEM2 build reports at position 1
# Per process: (COMPLETED, CACHED) in each run. The bwa-mem2 run resumes the minimap2 run.
TRACE = {
    "minimap2": {"PREPARE_REFERENCE": (1, 0), "SAMTOOLS_FAIDX": (1, 0), "DISPLAY_WINDOWS": (1, 0),
                 "CHECK_READS": (4, 0), "MINIMAP2_ALIGN": (4, 0), "SAMTOOLS_FLAGSTAT": (4, 0),
                 "WINDOW_COUNTS": (4, 0), "MOSDEPTH": (4, 0), "UCSC_BEDGRAPHTOBIGWIG": (4, 0)},
    "bwa-mem2": {"PREPARE_REFERENCE": (0, 1), "SAMTOOLS_FAIDX": (0, 1), "DISPLAY_WINDOWS": (0, 1),
                 "CHECK_READS": (0, 4), "BWAMEM2_INDEX": (1, 0), "BWAMEM2_MEM": (3, 0), "MINIMAP2_ALIGN": (0, 1),
                 "SAMTOOLS_FLAGSTAT": (3, 1), "WINDOW_COUNTS": (3, 1), "MOSDEPTH": (3, 1),
                 "UCSC_BEDGRAPHTOBIGWIG": (3, 1)},
}


def read_sam(path: Path) -> tuple[list[list[str]], list[list[str]]]:
    header, records = [], []
    for line in path.read_text().splitlines():
        (header if line.startswith("@") else records).append(line.split("\t"))
    return header, records


def program_command(header: list[list[str]], program: str) -> str:
    lines = [fields for fields in header if fields[0] == "@PG" and f"PN:{program}" in fields]
    assert len(lines) == 1, (program, lines)
    return next(field[3:] for field in lines[0] if field.startswith("CL:"))


def check_track(sam: Path, track: str, aligner: str, truth: dict[str, list]) -> int:
    """Check one BAM's header and records; return how many reads are not at their true position."""
    header, records = read_sam(sam)
    text = "\n".join("\t".join(fields) for fields in header)
    assert [fields for fields in header if fields[0] == "@HD" and "SO:coordinate" in fields], (track, header[0])
    assert [fields[1:] for fields in header if fields[0] == "@SQ"] == [["SN:plasmid", "LN:12447"]], track
    platform = "ONT" if track == "ont" else "ILLUMINA"
    assert [fields for fields in header if fields[0] == "@RG"] == \
        [["@RG", f"ID:{track}", f"SM:{track}", f"PL:{platform}"]], (track, text)
    assert "/home/" not in text, (track, "host path in the BAM header")
    programs = {field[3:] for fields in header if fields[0] == "@PG" for field in fields if field.startswith("PN:")}
    if track == "ont" or aligner == "minimap2":
        assert programs == {"minimap2", "samtools"}, (track, programs)
        command = program_command(header, "minimap2")
        assert command.startswith(MINIMAP2_COMMANDS[track]), (track, command)
        assert ("--frag=no" in command) == (track == "single"), (track, command)
    else:
        assert programs == {"bwa-mem2", "samtools"}, (track, programs)
        command = program_command(header, "bwa-mem2")
        assert command.startswith("bwa-mem2 mem -t "), (track, command)
        assert (" -p " in command) == (track == "interleaved"), (track, command)

    expected = sum(len(reads) for reads in truth.values())
    assert len(records) == expected, (track, f"{len(records)} records, the panel has {expected}")
    positions = [int(fields[3]) for fields in records]
    assert positions == sorted(positions), (track, "records are not in coordinate order")
    observed: dict[str, list] = {}
    for fields in records:
        name, flag = fields[0], int(fields[1])
        assert not flag & 0x904, (track, name, flag, "unmapped, secondary or supplementary record")
        assert fields[2] == "plasmid" and f"RG:Z:{track}" in fields[11:], (track, name, "contig or RG tag")
        mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
        if track in ("paired", "interleaved"):
            assert flag & 0x1 and mate and not (flag & 0x40 and flag & 0x80), (track, name, flag)
            assert fields[6] == "=", (track, name, fields[6])
        else:
            assert not flag & 0xC1, (track, name, flag, "pair flags on an unpaired read")
        observed.setdefault(name, []).append([mate, "-" if flag & 0x10 else "+", int(fields[3]), int(fields[7])])
    assert set(observed) == set(truth), (track, sorted(set(observed) ^ set(truth)))

    wrong = 0
    for name, reads in truth.items():
        got = sorted(observed[name])
        if track in ("paired", "interleaved"):   # each record names its mate's reported position
            assert [read[3] for read in got] == [got[1][2], got[0][2]], (track, name, got)
        if [read[:3] for read in got] == sorted(reads):
            continue
        # Only the known BWA-MEM2 defect is tolerated, and only in the bwa-mem2 run: the name's one forward read
        # that starts at bases 2-11 is reported at position 1, and everything else is where it belongs.
        eligible = [read for read in reads if read[1] == "+" and read[2] in MISPLACED_STARTS]
        assert aligner == "bwa-mem2" and track != "ont" and len(eligible) == 1, \
            (track, name, "got", got, "truth", sorted(reads))
        moved = sorted([*eligible[0][:2], 1] if read == eligible[0] else read for read in reads)
        assert [read[:3] for read in got] == moved, (track, name, "got", got, "truth", sorted(reads))
        wrong += 1
    region = int((sam.with_suffix(".region_count")).read_text())
    assert region == sum(1 for fields in records if int(fields[3]) <= 200), (track, region)
    return wrong


def main(run_dir: str, aligner: str) -> None:
    run = Path(run_dir)
    out = run / aligner
    truth = json.loads((run / "input" / "truth.json").read_text())
    alignments = out / "intermediates" / "alignments" / "plasmid"
    assert sorted(path.name for path in alignments.glob("*.bam")) == sorted(f"{track}.bam" for track in TRACKS)
    wrong = {}
    for track in TRACKS:
        assert (alignments / f"{track}.bam.bai").is_file(), track
        wrong[track] = check_track(run / "sam" / aligner / f"{track}.sam", track, aligner, truth[track])
    if aligner == "minimap2":
        assert not any(wrong.values()), wrong
    else:
        assert wrong["ont"] == 0 and all(wrong[track] > 0 for track in ILLUMINA), \
            ("the panel no longer shows the BWA-MEM2 misplacement; update the README caveat if the build changed", wrong)

    manifest = validate_bundle(out / "jbrowse" / "plasmid.jbrowse")
    assert manifest["run"]["illumina_aligner"] == aligner, manifest["run"]
    assert {group["track_id"]: group["preset"] for group in manifest["read_groups"]} == \
        {**{track: PRESETS[aligner] for track in ILLUMINA}, "ont": "minimap2 map-ont"}
    assert [group["counts"] for group in manifest["read_groups"]] == \
        [{"mapped": n, "total": n} for n in (sum(len(reads) for reads in truth[track].values()) for track in TRACKS)]
    assert "minimap2" in manifest["tool_versions"] and ("bwa-mem2" in manifest["tool_versions"]) == (aligner == "bwa-mem2")
    assert (out / "intermediates" / "references" / "plasmid" / "bwamem2").is_dir() == (aligner == "bwa-mem2")

    with (out / "pipeline_info" / f"execution_trace_{aligner}.txt").open(newline="") as handle:
        trace = list(csv.DictReader(handle, delimiter="\t"))
    rows = []
    for row in trace:
        name, _, tag = row["name"].partition(" (")
        process = name.rsplit(":", 1)[-1]
        rows.append((process, row["status"]))
        if process in ("BWAMEM2_MEM", "MINIMAP2_ALIGN"):
            task, = (run / "work").glob(row["hash"] + "*")
            command = (task / ".command.sh").read_text()
            assert ("samtools view -c -e '" in command) == (tag in ("plasmid.paired)", "plasmid.interleaved)")), row
    assert all(status in ("COMPLETED", "CACHED") for _, status in rows), rows
    counts = Counter(rows)
    seen = {process: (counts[(process, "COMPLETED")], counts[(process, "CACHED")])
            for process in {process for process, _ in rows} if process in TRACE[aligner] or process.startswith("BWAMEM2")}
    assert seen == TRACE[aligner], seen
    print(f"check_mapper: OK ({aligner}; reads not at their true position: {wrong})")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
