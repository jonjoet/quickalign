"""Facts about tests/fixtures shared by the integration checks, plus a samtools-free BAM header reader."""
import gzip
from pathlib import Path


def bam_header(path: Path) -> str:
    """SAM header text of a BAM. BAM is BGZF (concatenated gzip members), so stdlib gzip reads it;
    the check scripts run in the Python-only utility image, which has no samtools."""
    with gzip.open(path, "rb") as handle:
        if handle.read(4) != b"BAM\1":
            raise AssertionError(f"{path} is not a BAM file")
        length = int.from_bytes(handle.read(4), "little")
        return handle.read(length).decode("utf-8").rstrip("\0")

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests" / "fixtures"
REFERENCES = {"refA": FIXTURES / "refA.fasta", "refB": FIXTURES / "refB" / "assembly.fasta",
              "refC": FIXTURES / "refC.fasta"}
ANNOTATED = {"refA", "refB"}          # refC has no GFF -> schema_version 2 bundle
ILLUMINA_REFS = {"refA", "refC"}      # refB only receives Nanopore reads
TRACKS = ["short-reads", "paired-lane-1-o-brien", "interleaved-reads", "long-reads-ont"]
REF_TRACKS = {"refA": TRACKS, "refB": ["long-reads-ont"], "refC": TRACKS[:3]}          # reads.csv
REDUCED_REF_TRACKS = {"refA": TRACKS[:3], "refB": ["long-reads-ont"], "refC": TRACKS[:3]}  # reads-reduced.csv
LABELS = {
    "short-reads": "Short reads",
    "paired-lane-1-o-brien": "Paired 'lane' $1 (O'Brien)",
    "interleaved-reads": "Interleaved reads",
    "long-reads-ont": "Long reads, ONT",
}
PLATFORMS = {"short-reads": "ILLUMINA", "paired-lane-1-o-brien": "ILLUMINA",
             "interleaved-reads": "ILLUMINA", "long-reads-ont": "ONT"}
READ_REPORTS = {"short-reads": {"records": 2}, "paired-lane-1-o-brien": {"records": 4, "pairs": 2},
                "interleaved-reads": {"records": 2, "pairs": 1}, "long-reads-ont": {"records": 2}}
ZERO_MAPPED = {"refA": set(), "refB": set(), "refC": {"interleaved-reads"}}
BWA_INDEX_FILES = ["reference.0123", "reference.amb", "reference.ann", "reference.bwt.2bit.64", "reference.pac"]


def illumina_aligner(outdir: Path) -> str:
    """The --illumina_aligner of a finished run, from any of its bundle manifests (minimap2 unless bwa-mem2)."""
    import json
    manifest = next(Path(outdir).glob("jbrowse/*.jbrowse/manifest.json"))
    return json.loads(manifest.read_text())["run"]["illumina_aligner"]
