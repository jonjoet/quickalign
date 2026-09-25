#!/usr/bin/env python3
"""Compare a quickalign 0.1.0 bundle (OLD) with this pipeline's bundle (NEW) for the same inputs.

Must match exactly: file inventory, config.json, local.template.jbrowse, README.*,
resolve-local.*, reference/*, flagstat files, trix .ix/.ixx; decompressed GFF; BAM
records and @HD/@SQ/@RG header lines; manifest minus provenance fields.
Reported only: byte equality of the .gz/.tbi/.bam/.bai files (@PG lines differ by design).

Runs in the Python-only utility image. SAM text comes from DUMPS, which tests/parity.sh
writes with the pinned samtools BioContainer (one container per tool):
DUMPS/{old,new}/<bam path>.header.sam and .records.sam.
"""
import gzip
import json
import sys
from pathlib import Path

EXACT = ["config.json", "local.template.jbrowse", "README.txt", "README.html", "resolve-local.sh",
         "resolve-local.ps1", "resolve-local.cmd", "reference/assembly.fasta", "reference/assembly.fasta.fai",
         "trix/assembly.ix", "trix/assembly.ixx"]
PROVENANCE = ("application", "tool_versions", "run", "files")


def inventory(root):
    return sorted(p.relative_to(root).as_posix() for p in root.rglob("*")
                  if p.is_file() and not p.name.endswith(".local.jbrowse"))


def dump(dumps, side, bam, kind):
    return (Path(dumps) / side / f"{bam}.{kind}.sam").read_text()


def comparable_manifest(path):
    manifest = json.loads(path.read_text())
    for key in PROVENANCE:
        manifest.pop(key, None)
    manifest["reference"].pop("id", None)
    manifest["jbrowse"].pop("cli_version", None)
    return manifest


def main(old, new, dumps, report_path):
    old, new = Path(old), Path(new)
    report = {"exact": {}, "bytes_equal_informational": {}}
    assert inventory(old) == inventory(new), sorted(set(inventory(old)) ^ set(inventory(new)))
    for name in EXACT + [p for p in inventory(old) if p.endswith(".flagstat.txt")]:
        report["exact"][name] = (old / name).read_bytes() == (new / name).read_bytes()
    meta_old = json.loads((old / "trix/assembly_meta.json").read_text())
    meta_new = json.loads((new / "trix/assembly_meta.json").read_text())
    for meta in (meta_old, meta_new):
        meta.pop("dateCreated", None)  # the only field allowed to differ
    report["exact"]["trix/assembly_meta.json (minus dateCreated)"] = meta_old == meta_new
    with gzip.open(old / "annotation/features.gff3.gz", "rb") as a, gzip.open(new / "annotation/features.gff3.gz", "rb") as b:
        report["exact"]["annotation/features.gff3.gz (decompressed)"] = a.read() == b.read()
    for bam in [p for p in inventory(old) if p.endswith(".bam")]:
        keep = ("@HD", "@SQ", "@RG")
        head_old = [l for l in dump(dumps, "old", bam, "header").splitlines() if l.startswith(keep)]
        head_new = [l for l in dump(dumps, "new", bam, "header").splitlines() if l.startswith(keep)]
        report["exact"][f"{bam} (@HD/@SQ/@RG)"] = head_old == head_new
        report["exact"][f"{bam} (records)"] = dump(dumps, "old", bam, "records") == dump(dumps, "new", bam, "records")
    report["exact"]["manifest.json (minus provenance)"] = comparable_manifest(old / "manifest.json") == comparable_manifest(new / "manifest.json")
    for name in inventory(old):
        if name.endswith((".gz", ".tbi", ".bam", ".bai")):
            report["bytes_equal_informational"][name] = (old / name).read_bytes() == (new / name).read_bytes()
    Path(report_path).write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    failures = [name for name, ok in report["exact"].items() if not ok]
    assert not failures, failures
    print("compare_bundles: OK")


if __name__ == "__main__":
    main(*sys.argv[1:5])
