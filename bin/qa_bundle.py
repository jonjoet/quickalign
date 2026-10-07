#!/usr/bin/env python3
"""quickalign bundle contract, manifest schemas 3/4 (standard library only).

A bundle holds one reference and, per read group, the full BAM, a full-data coverage BigWig and zero or more
sampled display BAMs (README.md, "Outputs" and "Display tracks and coverage"). This module writes config.json,
manifest.json and the READMEs, and validates a finished bundle. Schemas 1 and 2 (quickalign 0.1.0 parity) were
retired in issue #2.
"""
from __future__ import annotations

import hashlib
import json
import re
import stat
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path, PurePosixPath
from typing import Any
from urllib.parse import urlsplit

from qa_common import SAFE_TOKEN, WINDOW_BP, WINDOW_STEP_BP, ValidationError, level_tag

SCHEMA_VERSION = 3
MAX_MANIFEST_BYTES = 2 * 1024 * 1024
MAX_CONFIG_BYTES = 16 * 1024 * 1024
MAX_SCHEMA4_MANIFEST_BYTES = MAX_CONFIG_BYTES
ASSEMBLY = "assembly"
REFERENCE_TRACK_ID = "assembly-ReferenceSequenceTrack"
ANNOTATION_TRACK_ID = "annotation"
OVERLAY_TRACK_ID = "overlay:coverage"   # ':' never occurs in a generated track ID, so no label can collide
LOCAL_ROOT_TOKEN = "__QUICKALIGN_BUNDLE_ROOT__"
TEXT_ATTRIBUTES = "Name,ID,gene,gene_name,locus_tag,Alias"
REFERENCE_FILES = ("reference/assembly.fasta", "reference/assembly.fasta.fai")
ANNOTATION_FILES = ("annotation/features.gff3.gz", "annotation/features.gff3.gz.tbi")
TRIX_FILES = ("trix/assembly.ix", "trix/assembly.ixx", "trix/assembly_meta.json")
RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
BASE_FILES = ("config.json", "README.html", "README.txt", "local.template.jbrowse", *RESOLVERS, *REFERENCE_FILES)
COVERAGE_FLAG_FILTER = 1796   # mosdepth --flag in modules/local/mosdepth/main.nf
COVERAGE_SEMANTICS = (
    "per-base depth from mosdepth over the full BAM: excludes unmapped, secondary, QC-fail and duplicate records "
    "(flag 1796); counts supplementary records; counts overlapping mates of a pair once; does not count deletions "
    "(equals samtools depth -a -s)"
)
DENSITY_COUNT = ("records overlapping the window, every flag, including placed unmapped records "
                 "(one-pass BAM scan; equals samtools view -c over the window)")
SAMPLING_METHOD = (
    "samtools view --subsample-seed SEED --subsample P, with P = target / densest window count: selection hashes the "
    "read name, so every record of a template is kept or dropped together, and levels sampled with one seed are nested"
)
SKIPPED_TOO_DENSE = " — dense regions will not render; sampled display tracks disabled; use coverage"
TOO_DENSE = " — dense regions will not render; use a display track"
LEVEL_FIELDS = ("track_id", "status", "target", "ceiling", "seed",
                "source_contig", "source_start", "source_end", "source_count")
BUILT_FIELDS = ("probability", "display_records", "display_contig", "display_start", "display_end", "display_count")
CALLER_FILES = {"native.vcf", "native.stderr.log", "alleles.tsv.gz", "accepted.vcf.gz", "accepted.vcf.gz.tbi"}
COMPOSITION_FILES = {"counts.tsv.gz", "counts.tsv.gz.tbi", "depth.bw"}
FRACTION_FILES = {f"{base}.bw" for base in "ACGT"}
MIXED_PINS = {
    "freebayes": ("1.3.10", "quay.io/biocontainers/freebayes:1.3.10--h3752d28_1@sha256:212b2e7182fec427e0d6956ac8e9636e87de9a19c92cb7a20326a9ce8f99a9c6"),
    "samtools": ("1.22.1", "quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2"),
    "htslib": ("1.22.1", "quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293"),
    "bedGraphToBigWig": ("482", "quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a"),
}
MIXED_TOOL_ALIASES = {
    "bgzip": "htslib", "tabix": "htslib", "htslib": "htslib",
    "freebayes": "freebayes", "samtools": "samtools",
    "bedGraphToBigWig": "bedGraphToBigWig", "ucsc-bedgraphtobigwig": "bedGraphToBigWig",
}
MIXED_README = """
Mixed population (select these tracks from the track selector)
Caller and composition both use the canonical full BAM (alignments/<track>.bam), never a sampled display BAM.
Filtered alternate-observation fraction (AO/DP); not a genotype frequency or clone abundance.
Caller AO/DP uses FreeBayes ALT observations over its full site DP, not INFO/AF or genotypes.
Complex REF/ALT events retain their native identity and are not per-base composition estimates.
N-containing accepted records are observations against unknown reference bases, not evidence of mutation or mixture.
No accepted variants means none passed these calling rules; it does not mean no alternative observations were present.
A/C/G/T fractions use the full BAM and the documented composition filters. No usable A/C/G/T observations means missing composition, not reference-only.
The denominator is filtered ACGT depth; each numerator sums that base's forward and reverse observations.
Fractions have gaps at undefined positions. Composition depth includes zeros and observations below the caller's
minimum depth. Full BAM, sampled display BAM, caller DP, composition depth and mosdepth coverage have distinct
meanings. Calling and composition retain supplementary alignments (exclude flag mask 1796); overlapping
segments can contribute multiple observations. Composition uses MQ/BQ filters, BAQ disabled, anomalous pairs
included, no configured depth cap, and htslib 1.22.1 proper-pair overlap adjustment. Caller overlaps use native
FreeBayes behavior. These are alignment observations, not independent molecule counts or rare-sensitivity guarantees.

Every group's mixed/<track>/caller/ contains byte-preserved native.vcf and native.stderr.log, all emitted ALT
observations in alleles.tsv.gz, and the derived accepted.vcf.gz with its .tbi index. QA_AF and QA count fields
appear in variant details. Native sample names are safe track IDs; manifest.json maps them to labels.
mixed/<track>/composition/ contains exact all-position counts.tsv.gz and counts.tsv.gz.tbi, depth.bw and
A.bw/C.bw/G.bw/T.bw when usable ACGT observations exist. Counts include strand-specific A/C/G/T/N/deletion/skip
observations; fractions exclude N, deletion gaps and reference skips. Download the count table and index together;
read the entire table with gzip -dc counts.tsv.gz, or query it with tabix counts.tsv.gz 'contig:start-end'.
For contig names containing ':' use tabix -R with a tab-separated contig/start/end query file instead.
Each analysis.json records the effective policy, pinned tools, commands, status and file hashes. Native and derived
products remain in this bundle and ZIP regardless of intermediate publication. No accepted-call or composition
track opens automatically. No-call results are not evidence of reference-only reads or an absence of variation.
"""


def _json_bytes(value: Any) -> bytes:
    return (json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n").encode()


def _write_json(path: Path, value: Any) -> None:
    path.write_bytes(_json_bytes(value))


def _location(uri: str) -> dict[str, str]:
    return {"locationType": "UriLocation", "uri": uri}


def _localize_config(value: Any) -> Any:
    """Create the Desktop template without changing portable configuration."""
    if isinstance(value, list):
        return [_localize_config(item) for item in value]
    if not isinstance(value, dict):
        return value
    result = {key: _localize_config(item) for key, item in value.items()}
    if "localPath" in result or result.get("locationType") == "LocalPathLocation":
        raise ValidationError("Portable config must not contain local filesystem locations")
    if "uri" in result:
        relative = _safe_relative(result["uri"], context="local template")
        if "baseUri" in result:
            raise ValidationError("Portable config locations must not contain baseUri")
        result.pop("uri")
        result.update(locationType="LocalPathLocation", localPath=f"{LOCAL_ROOT_TOKEN}/{relative}")
    return result


def _iter_inventory_files(root: Path) -> Iterable[Path]:
    for path in sorted(root.rglob("*"), key=lambda item: item.relative_to(root).as_posix()):
        relative = path.relative_to(root)
        mode = path.lstat().st_mode
        if stat.S_ISLNK(mode):
            raise ValidationError(f"Symlinks are forbidden in bundles: {relative.as_posix()}")
        if not (stat.S_ISREG(mode) or stat.S_ISDIR(mode)):
            raise ValidationError(f"Unsupported filesystem entry in bundle: {relative.as_posix()}")
        if stat.S_ISREG(mode) and relative.as_posix() != "manifest.json" and not relative.name.endswith(".local.jbrowse"):
            yield path


def _file_record(root: Path, path: Path) -> dict[str, Any]:
    return {
        "path": path.relative_to(root).as_posix(),
        "size": path.stat().st_size,
        "sha256": _sha256(path),
    }


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _safe_relative(value: Any, *, context: str) -> PurePosixPath:
    if not isinstance(value, str) or not value or "\\" in value or "\x00" in value:
        raise ValidationError(f"Unsafe relative path in {context}")
    parsed = urlsplit(value)
    if parsed.scheme or parsed.netloc or parsed.query or parsed.fragment or value.startswith("/"):
        raise ValidationError(f"Non-relative URI in {context}: {value!r}")
    path = PurePosixPath(value)
    if path.is_absolute() or ".." in path.parts or "." in path.parts:
        raise ValidationError(f"Unsafe relative path in {context}: {value!r}")
    if not path.parts or re.match(r"^[A-Za-z]:", path.parts[0]):
        raise ValidationError(f"Unsafe relative path in {context}: {value!r}")
    return path


def _contained_regular_file(root: Path, relative: PurePosixPath, *, context: str) -> Path:
    candidate = root.joinpath(*relative.parts)
    current = root
    for part in relative.parts:
        current = current / part
        try:
            mode = current.lstat().st_mode
        except FileNotFoundError as exc:
            raise ValidationError(f"Missing file in {context}: {relative.as_posix()}") from exc
        if stat.S_ISLNK(mode):
            raise ValidationError(f"Symlink is forbidden in {context}: {relative.as_posix()}")
    if not candidate.is_file():
        raise ValidationError(f"Expected regular file in {context}: {relative.as_posix()}")
    try:
        candidate.resolve(strict=True).relative_to(root.resolve(strict=True))
    except ValueError as exc:
        raise ValidationError(f"Path escapes bundle in {context}: {relative.as_posix()}") from exc
    return candidate


def _config_uris(value: Any) -> Iterable[str]:
    if isinstance(value, dict):
        if "localPath" in value or value.get("locationType") == "LocalPathLocation":
            raise ValidationError("Portable config must not contain local filesystem locations")
        if "uri" in value:
            yield value["uri"]
        for nested in value.values():
            yield from _config_uris(nested)
    elif isinstance(value, list):
        for nested in value:
            yield from _config_uris(nested)


def _read_json(path: Path, *, label: str, maximum: int) -> Any:
    try:
        if path.stat().st_size > maximum:
            raise ValidationError(f"{label} exceeds the {maximum}-byte limit")
        with path.open("rb") as stream:
            payload = stream.read(maximum + 1)
        if len(payload) > maximum:
            raise ValidationError(f"{label} exceeds the {maximum}-byte limit")
        def unique_object(pairs):
            result = {}
            for key, value in pairs:
                if key in result:
                    raise ValidationError(f"{label} contains duplicate JSON fields")
                result[key] = value
            return result
        return json.loads(payload.decode("utf-8"), object_pairs_hook=unique_object)
    except ValidationError:
        raise
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, RecursionError) as exc:
        raise ValidationError(f"{label} is not valid bounded UTF-8 JSON") from exc


def _read_manifest(path: Path) -> Any:
    """Schema 4 embeds complete producer records; both schemas still have bounded reads."""
    manifest = _read_json(path, label="manifest.json", maximum=MAX_SCHEMA4_MANIFEST_BYTES)
    is_schema4 = isinstance(manifest, dict) and type(manifest.get("schema_version")) is int \
        and manifest["schema_version"] == 4
    if not is_schema4 and path.stat().st_size > MAX_MANIFEST_BYTES:
        raise ValidationError(f"manifest.json exceeds the {MAX_MANIFEST_BYTES}-byte limit")
    return manifest


def parse_flagstat(text: str) -> tuple[int, int]:
    """Return (mapped, total) from samtools flagstat text (quickalign 0.1.0 rule)."""
    total = mapped = 0
    for line in text.splitlines():
        match = re.match(r"^(\d+) \+ (\d+) (.*)$", line)
        if not match:
            continue
        count = int(match.group(1)) + int(match.group(2))
        description = match.group(3)
        if description.startswith("in total "):
            total = count
        elif description.startswith("mapped ("):
            mapped = count
    return mapped, total


def load_contigs(path: Path) -> dict[str, int]:
    return {name: int(length) for name, length in json.loads(path.read_text(encoding="utf-8"))}


@dataclass(frozen=True)
class Window:
    contig: str
    start: int
    end: int
    count: int

    def as_dict(self) -> dict[str, Any]:
        return {"contig": self.contig, "start": self.start, "end": self.end, "count": self.count}


@dataclass(frozen=True)
class DisplayLevel:
    """One target: sampled/not_needed (DISPLAY_LEVEL) or explicitly skipped (DISPLAY_SKIPPED)."""
    track_id: str
    target: int
    status: str                      # "built", "not_needed" or "skipped"
    ceiling: int
    seed: int
    source: Window                   # densest window of the full BAM
    probability: float | None = None
    records: int | None = None       # records in the display BAM
    display: Window | None = None    # densest window of the display BAM

    @property
    def tag(self) -> str:
        return level_tag(self.target)

    @property
    def display_track_id(self) -> str:
        return f"{self.track_id}:display-{self.tag}"

    @property
    def files(self) -> tuple[str, str]:
        bam = f"alignments/display/{self.track_id}.{self.tag}.bam"
        return bam, f"{bam}.bai"


@dataclass(frozen=True)
class BundleTrack:
    track_id: str
    label: str
    technology: str
    layout: str
    read1: str
    read2: str | None
    levels: tuple[DisplayLevel, ...]
    mapped: int = 0
    total: int = 0
    analysis: str | None = None      # immutable serialized mixed record; absent preserves schema 3

    @property
    def skipped(self) -> bool:
        return self.levels[0].status == "skipped"

    @property
    def mixed(self) -> dict | None:
        return json.loads(self.analysis) if self.analysis is not None else None

    @property
    def name(self) -> str:
        return f"{self.label} ({self.layout})"

    @property
    def densest(self) -> Window:
        return self.levels[0].source

    @property
    def over_ceiling(self) -> bool:
        return self.densest.count > self.levels[0].ceiling

    @property
    def built(self) -> tuple[DisplayLevel, ...]:
        return tuple(level for level in self.levels if level.status == "built")

    @property
    def default_track_id(self) -> str:
        first = self.levels[0]
        return first.display_track_id if first.status == "built" else self.track_id

    @property
    def coverage_track_id(self) -> str:
        return f"{self.track_id}:coverage"

    @property
    def coverage_file(self) -> str:
        return f"coverage/{self.track_id}.bw"

    @property
    def full_files(self) -> tuple[str, str, str]:
        return (f"alignments/{self.track_id}.bam", f"alignments/{self.track_id}.bam.bai",
                f"alignments/{self.track_id}.flagstat.txt")

    @property
    def files(self) -> tuple[str, ...]:
        mixed_files = ()
        if self.mixed is not None:
            mixed_files = tuple(name for kind in ("caller", "composition") for name in (
                self.mixed[kind]["metadata_file"],
                *(f'{self.mixed[kind]["directory"]}/{record["path"]}'
                  for record in self.mixed[kind]["metadata"]["files"]),
            ))
        return (*self.full_files, self.coverage_file, *(name for level in self.built for name in level.files),
                *mixed_files)


def _check_window(window: Window, where: str) -> None:
    if not isinstance(window.contig, str) or not window.contig or any(
            type(value) is not int for value in (window.start, window.end, window.count)) or \
            window.start < 0 or window.end <= window.start or window.count < 0:
        raise ValidationError(f"Invalid density window in {where}")


def _check_level(level: DisplayLevel) -> None:
    if not isinstance(level.track_id, str) or not SAFE_TOKEN.fullmatch(level.track_id):
        raise ValidationError(f"Unsafe track ID in display level: {level.track_id!r}")
    where = f"display level {level.tag} of {level.track_id}"
    if any(type(value) is not int for value in (level.target, level.ceiling, level.seed)) or \
            level.target < 1 or level.ceiling <= level.target or level.seed < 0:
        raise ValidationError(f"Invalid target, ceiling or seed in {where}")
    _check_window(level.source, where)
    if level.status in ("not_needed", "skipped"):
        if level.status == "not_needed" and level.source.count > level.target:
            raise ValidationError(f"{where} is marked not needed but its densest window is above the target")
        if (level.probability, level.records, level.display) != (None, None, None):
            raise ValidationError(f"{where} is marked {level.status} but has sampling results")
        return
    if level.status != "built" or level.probability is None or level.records is None or level.display is None:
        raise ValidationError(f"Invalid status in {where}")
    if level.source.count <= level.target:
        raise ValidationError(f"{where} was built but its densest window is not above the target")
    if not 0 < level.probability < 1 or abs(level.probability - level.target / level.source.count) > 1e-9:
        raise ValidationError(f"{where} has probability {level.probability}, expected target / densest")
    _check_window(level.display, where)
    if level.display.count > level.ceiling:
        raise ValidationError(f"{where} exceeds the ceiling ({level.display.count} > {level.ceiling})")
    if level.records < level.display.count:
        raise ValidationError(f"{where} has more records in one window than in the file")


def parse_level(text: str) -> DisplayLevel:
    """Parse a DISPLAY_LEVEL level record (key<TAB>value lines)."""
    fields: dict[str, str] = {}
    for line in text.splitlines():
        key, sep, value = line.partition("\t")
        if not sep or key in fields:
            raise ValidationError(f"Malformed display level line: {line!r}")
        fields[key] = value
    expected = set(LEVEL_FIELDS) | (set(BUILT_FIELDS) if fields.get("status") == "built" else set())
    if set(fields) != expected:
        raise ValidationError(f"Display level fields {sorted(fields)} do not match status {fields.get('status')!r}")
    try:
        level = DisplayLevel(
            track_id=fields["track_id"], target=int(fields["target"]), status=fields["status"],
            ceiling=int(fields["ceiling"]), seed=int(fields["seed"]),
            source=Window(fields["source_contig"], int(fields["source_start"]), int(fields["source_end"]),
                          int(fields["source_count"])),
        )
        if level.status == "built":
            level = replace(
                level, probability=float(fields["probability"]), records=int(fields["display_records"]),
                display=Window(fields["display_contig"], int(fields["display_start"]), int(fields["display_end"]),
                               int(fields["display_count"])),
            )
    except ValueError as exc:
        raise ValidationError(f"Display level has a non-numeric value: {exc}") from exc
    _check_level(level)
    return level


def load_levels(texts: Iterable[str], track_ids: list[str], targets: list[int]) -> dict[str, tuple[DisplayLevel, ...]]:
    """Exactly one level per (track, target); each track's levels in target order, sharing one density scan."""
    found: dict[tuple[str, int], DisplayLevel] = {}
    for text in texts:
        level = parse_level(text)
        key = (level.track_id, level.target)
        if key in found:
            raise ValidationError(f"Display level {level.tag} of {level.track_id} appears more than once")
        found[key] = level
    expected = {(track_id, target) for track_id in track_ids for target in targets}
    if set(found) != expected:
        raise ValidationError(f"Display levels do not match tracks x targets: missing {sorted(expected - set(found))}, "
                              f"unexpected {sorted(set(found) - expected)}")
    result = {track_id: tuple(found[(track_id, target)] for target in targets) for track_id in track_ids}
    for track_id, levels in result.items():
        if len({(level.source, level.ceiling, level.seed) for level in levels}) != 1:
            raise ValidationError(f"Display levels of {track_id} disagree on the density scan, ceiling or seed")
    return result


def levels_from_dir(directory: Path, inputs: dict) -> dict[str, tuple[DisplayLevel, ...]]:
    texts = [path.read_text(encoding="utf-8") for path in sorted(Path(directory).glob("*.level.tsv"))]
    result = load_levels(texts, [item["track_id"] for item in inputs["tracks"]], inputs["run"]["display_targets"])
    _check_input_levels(inputs, result)
    return result


def _alignments_track(track_id: str, name: str, category: list[str], metadata: dict[str, Any], bam: str) -> dict[str, Any]:
    return {
        "type": "AlignmentsTrack", "trackId": track_id, "name": name, "assemblyNames": [ASSEMBLY],
        "category": category, "metadata": metadata,
        "adapter": {"type": "BamAdapter", "bamLocation": _location(bam),
                    "index": {"indexType": "BAI", "location": _location(f"{bam}.bai")}},
    }


def make_config(contigs: dict[str, int], annotation_display: str | None,
                tracks: tuple[BundleTrack, ...]) -> dict[str, Any]:
    """Portable config.json (before JBROWSE_TEXT_INDEX adds text search for annotated bundles)."""
    if not contigs:
        raise ValidationError("The reference has no contigs")
    if not tracks:
        raise ValidationError("A bundle needs at least one track")
    annotated = annotation_display is not None
    jbrowse_tracks: list[dict[str, Any]] = []
    if annotated:
        jbrowse_tracks.append({
            "type": "FeatureTrack", "trackId": ANNOTATION_TRACK_ID, "name": annotation_display,
            "assemblyNames": [ASSEMBLY],
            "adapter": {
                "type": "Gff3TabixAdapter",
                "gffGzLocation": _location(ANNOTATION_FILES[0]),
                "index": {"indexType": "TBI", "location": _location(ANNOTATION_FILES[1])},
            },
        })
    jbrowse_tracks.append({
        "type": "MultiQuantitativeTrack", "trackId": OVERLAY_TRACK_ID, "name": "Coverage (all read groups)",
        "assemblyNames": [ASSEMBLY], "category": ["Coverage"],
        "adapter": {"type": "MultiWiggleAdapter", "subadapters": [
            {"type": "BigWigAdapter", "name": track.name, "bigWigLocation": _location(track.coverage_file)}
            for track in tracks
        ]},
        "displays": [{"type": "MultiLinearWiggleDisplay", "displayId": f"{OVERLAY_TRACK_ID}-MultiLinearWiggleDisplay",
                      "defaultRendering": "multiline"}],
    })
    for track in tracks:
        category = ["Alignments", track.technology.title(), track.label]
        metadata = {"technology": track.technology, "layout": track.layout, "read1": track.read1,
                    "read2": track.read2, "readGroupId": track.track_id}
        jbrowse_tracks.append(_alignments_track(
            track.track_id, f"{track.name} · full" + ((SKIPPED_TOO_DENSE if track.skipped else TOO_DENSE) if track.over_ceiling else ""), category, metadata,
            track.full_files[0]))
        for level in track.built:
            jbrowse_tracks.append(_alignments_track(
                level.display_track_id, f"{track.name} · display ~{level.tag}/100 kb", category,
                {**metadata, "displayTarget": level.target, "samplingProbability": level.probability,
                 "samplingSeed": level.seed},
                level.files[0]))
        jbrowse_tracks.append({
            "type": "QuantitativeTrack", "trackId": track.coverage_track_id,
            "name": f"{track.name} · coverage (all reads)", "assemblyNames": [ASSEMBLY], "category": category,
            "adapter": {"type": "BigWigAdapter", "bigWigLocation": _location(track.coverage_file)},
        })
        if track.mixed is not None:
            jbrowse_tracks.extend(_mixed_config(track))
    first_contig, first_length = next(iter(contigs.items()))
    visible = [REFERENCE_TRACK_ID, *([ANNOTATION_TRACK_ID] if annotated else []), OVERLAY_TRACK_ID]
    if not (tracks[0].skipped and tracks[0].over_ceiling):
        visible.append(tracks[0].default_track_id)
    return {
        "assemblies": [{
            "name": ASSEMBLY,
            "sequence": {
                "type": "ReferenceSequenceTrack", "trackId": REFERENCE_TRACK_ID,
                "adapter": {"type": "IndexedFastaAdapter", "fastaLocation": _location(REFERENCE_FILES[0]),
                            "faiLocation": _location(REFERENCE_FILES[1])},
            },
        }],
        "configuration": {"disableAnalytics": True},
        "tracks": jbrowse_tracks,
        "defaultSession": {
            "name": "quickalign default",
            "views": [{
                "id": "linearGenomeView", "type": "LinearGenomeView",
                "init": {"assembly": ASSEMBLY, "loc": f"{first_contig}:1..{min(first_length, WINDOW_BP)}",
                         "tracks": visible},
            }],
        },
    }


def _policy_record(targets: list[int], ceiling: int, seed: int) -> dict[str, Any]:
    return {"targets": targets, "ceiling": ceiling, "seed": seed, "window_bp": WINDOW_BP,
            "window_step_bp": WINDOW_STEP_BP, "long_contig_window_bp": WINDOW_BP + WINDOW_STEP_BP,
            "count": DENSITY_COUNT, "method": SAMPLING_METHOD}


def _level_record(level: DisplayLevel) -> dict[str, Any]:
    record: dict[str, Any] = {"target": level.target, "tag": level.tag, "status": level.status}
    if level.status == "built":
        record.update(track_id=level.display_track_id, files=list(level.files), probability=level.probability,
                      records=level.records, densest_window=level.display.as_dict())
    return record


def _read_group_record(track: BundleTrack) -> dict[str, Any]:
    record = {
        "label": track.label, "technology": track.technology, "layout": track.layout, "track_id": track.track_id,
        "input_display_names": [track.read1, *([track.read2] if track.read2 else [])],
        "preset": "bwa-mem2 mem" if track.technology == "illumina" else "minimap2 map-ont",
        "counts": {"mapped": track.mapped, "total": track.total},
        "files": list(track.files),
        "full": {"track_id": track.track_id, "densest_window": track.densest.as_dict(),
                 "over_ceiling": track.over_ceiling},
        "coverage": {"track_id": track.coverage_track_id, "file": track.coverage_file, "tool": "mosdepth",
                     "flag_filter": COVERAGE_FLAG_FILTER, "semantics": COVERAGE_SEMANTICS},
        "display_levels": [_level_record(level) for level in track.levels],
        "default_track_id": track.default_track_id,
    }
    if track.mixed is not None:
        record["mixed_population"] = track.mixed
    return record


def _shared_policy(tracks: tuple[BundleTrack, ...]) -> tuple[list[int], int, int]:
    first = tracks[0].levels[0]
    targets = [level.target for level in tracks[0].levels]
    if not targets or len(set(targets)) != len(targets):
        raise ValidationError("Display targets must be nonempty and distinct")
    for track in tracks:
        if [level.target for level in track.levels] != targets or any(
                (level.ceiling, level.seed) != (first.ceiling, first.seed) for level in track.levels):
            raise ValidationError(f"Track {track.track_id} was sampled with a different display policy")
    return targets, first.ceiling, first.seed


def make_manifest(
    root: Path, *, sample_name: str, reference_id: str, reference_display: str, annotation_display: str | None,
    contigs: dict[str, int], tracks: tuple[BundleTrack, ...], tool_versions: dict[str, str], run: dict[str, Any],
) -> dict[str, Any]:
    annotated = annotation_display is not None
    skip = tracks[0].skipped
    mixed = tracks[0].analysis is not None
    _check_track_state(tracks, mixed, skip)
    inventory = [_file_record(root, path) for path in _iter_inventory_files(root)]
    by_path = {record["path"]: record for record in inventory}
    final = []
    for track in tracks:
        if mixed:
            analysis = track.mixed
            analysis["source"] = _mixed_source(track.track_id, by_path)
            track = replace(track, analysis=json.dumps(analysis, sort_keys=True))
        final.append(track)
    policy = _policy_record(*_shared_policy(tracks))
    if mixed or skip:
        policy["skip_display_tracks"] = skip
    manifest = {
        "schema": "quickalign-bundle",
        "schema_version": 4 if mixed or skip else SCHEMA_VERSION,
        "application": {"name": "quickalign", "version": run.get("pipeline_version", "unknown"), "engine": "nextflow"},
        "sample_name": sample_name,
        "reference": {"id": reference_id, "display_name": reference_display, "files": list(REFERENCE_FILES),
                      "contigs": [{"name": name, "length": length} for name, length in contigs.items()]},
        "annotation": {"display_name": annotation_display, "track_id": ANNOTATION_TRACK_ID,
                       "files": list(ANNOTATION_FILES)} if annotated else None,
        "display_policy": policy,
        "coverage_overlay_track_id": OVERLAY_TRACK_ID,
        "read_groups": [_read_group_record(track) for track in final],
        "warnings": [],
        "tool_versions": dict(sorted(tool_versions.items())),
        "run": dict(sorted(run.items())),
        "jbrowse": {
            "cli_version": tool_versions.get("jbrowse", "not used"),
            "compatibility": "JBrowse 2 Desktop 4.3.0",
            "annotation_track_id": ANNOTATION_TRACK_ID if annotated else None,
            "text_index_attributes": TEXT_ATTRIBUTES.split(",") if annotated else [],
        },
        "files": inventory,
    }
    if mixed or skip:
        manifest["mixed_population"] = {"enabled": mixed}
    return manifest


README_TEMPLATE = """quickalign JBrowse Desktop bundle: {sample}

Opening the bundle
1. Keep this entire directory together.
2. On Linux/macOS, run bash resolve-local.sh from a terminal (Bash required; no Python needed).
3. On Windows, double-click resolve-local.cmd (prefers PowerShell 7/pwsh, falls back to Windows PowerShell),
   or run resolve-local.ps1 in PowerShell.
4. Open the generated {sample}.local.jbrowse file in JBrowse Desktop 4.3.0.
   If the folder was renamed, the generated filename uses its current name.

The initial view shows the reference{annotation}, the coverage overlay and the first read group's default
alignment track at the first contig (up to 100,000 bases). Every other track is in the track selector.

The tracks
- "Coverage (all read groups)": every read group's full-data coverage, one line each (coverage/<track>.bw).
  Switch it to a log scale with the track menu: Score > Scale type > Log scale.
- "<label> (<layout>) · display ~N/100 kb": a sampled copy of the alignments with about N records in the densest
  100 kb window, never more than --display_ceiling, so JBrowse can draw it. A sampled read's mate and other
  alignments are always kept. manifest.json records the sampling probability and seed.
- "<label> (<layout>) · full": every alignment (alignments/<track>.bam). When its name says dense regions will
  not render, JBrowse cannot draw it in those regions at any zoom; use the display and coverage tracks there.
  The full BAM stays complete for downloads and command-line tools.
- "<label> (<layout>) · coverage (all reads)": one read group's coverage on its own.
- "Max layout height reached" on a deep alignment track is normal: JBrowse draws the rows that fit.

config.json stays portable and unchanged; local.template.jbrowse uses a bundle-root token.
The generated local file contains paths for the bundle's current location. Run the resolver
again after moving the directory. Browser-downloaded archives may be blocked by Windows
Mark-of-the-Web; unblock the archive or scripts in Windows Properties if necessary.
"""


def write_readmes(root: Path, sample: str, *, annotated: bool, tracks: tuple[BundleTrack, ...] = ()) -> None:
    text = README_TEMPLATE.format(sample=sample, annotation=", the annotation" if annotated else "")
    if tracks and tracks[0].skipped:
        start = text.index('The initial view shows')
        end = text.index('config.json stays portable')
        initial = f"The initial view contains reference{', annotation' if annotated else ''} and coverage only."
        if not tracks[0].over_ceiling:
            initial = f"The initial view contains reference{', annotation' if annotated else ''}, coverage and the first read group's full alignment."
        track_text = """
Full alignments remain available in the track selector. Sampled display tracks were disabled.

The tracks
- Coverage (all read groups): full-data coverage, one line per read group.
  Switch it to a log scale with the track menu: Score > Scale type > Log scale.
- Full alignments: every alignment in alignments/<track>.bam, available for downloads and command-line tools.
"""
        if any(track.over_ceiling for track in tracks):
            track_text += "  Dense regions will not render; sampled display tracks disabled; use coverage.\n"
        track_text += """
- Coverage (all reads): one read group's coverage on its own.
- "Max layout height reached" on a deep alignment track is normal: JBrowse draws the rows that fit.

"""
        text = text[:start] + initial + track_text + text[end:]
    if any(track.analysis is not None for track in tracks):
        text += MIXED_README
    (root / "README.txt").write_text(text, encoding="utf-8", newline="\n")
    escaped = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    (root / "README.html").write_text(
        f"<!doctype html><meta charset=\"utf-8\"><title>quickalign bundle</title><pre>{escaped}</pre>\n",
        encoding="utf-8", newline="\n",
    )


def _inventory(root: Path, records: Any) -> set[str]:
    if not isinstance(records, list):
        raise ValidationError("Manifest file inventory must be a list")
    seen: set[str] = set()
    for record in records:
        if not isinstance(record, dict):
            raise ValidationError("Invalid manifest file record")
        relative = _safe_relative(record.get("path"), context="manifest inventory")
        name = relative.as_posix()
        if name in seen or name == "manifest.json" or relative.name.endswith(".local.jbrowse"):
            raise ValidationError(f"Invalid manifest inventory entry: {name}")
        seen.add(name)
        candidate = _contained_regular_file(root, relative, context="manifest inventory")
        if type(record.get("size")) is not int or record["size"] < 0 or record["size"] != candidate.stat().st_size:
            raise ValidationError(f"Size mismatch for {name}")
        if not isinstance(record.get("sha256"), str) or not re.fullmatch(r"[0-9a-f]{64}", record["sha256"]):
            raise ValidationError(f"Invalid SHA-256 provenance for {name}")
    return seen


def _window(value: Any) -> Window:
    if not isinstance(value, dict) or set(value) != {"contig", "start", "end", "count"} or not all(
            type(value[key]) is int for key in ("start", "end", "count")):
        raise ValidationError("Invalid densest_window in manifest")
    return Window(value["contig"], value["start"], value["end"], value["count"])


def tracks_from_manifest(manifest: dict[str, Any]) -> tuple[BundleTrack, ...]:
    """Rebuild the tracks from a manifest; validate_bundle then requires the manifest to equal their records."""
    try:
        policy = manifest["display_policy"]
        tracks = []
        for group in manifest["read_groups"]:
            source = _window(group["full"]["densest_window"])
            levels = []
            for record in group["display_levels"]:
                level = DisplayLevel(group["track_id"], record["target"], record["status"], policy["ceiling"],
                                     policy["seed"], source)
                if record["status"] == "built":
                    level = replace(level, probability=record["probability"], records=record["records"],
                                    display=_window(record["densest_window"]))
                _check_level(level)
                levels.append(level)
            names = group["input_display_names"]
            tracks.append(BundleTrack(group["track_id"], group["label"], group["technology"], group["layout"],
                                      names[0], names[1] if len(names) > 1 else None, tuple(levels),
                                      group["counts"]["mapped"], group["counts"]["total"],
                                      json.dumps(group["mixed_population"], sort_keys=True)
                                      if "mixed_population" in group else None))
    except (KeyError, TypeError, IndexError, AttributeError) as exc:
        raise ValidationError(f"Manifest read groups are malformed: {exc!r}") from exc
    if not tracks or len({track.track_id for track in tracks}) != len(tracks) or any(not track.levels for track in tracks):
        raise ValidationError("Manifest needs read groups with unique track IDs and display levels")
    return tuple(tracks)


def _check_trix(search: Any) -> None:
    def uri(value: Any) -> Any:
        return value.get("uri") if isinstance(value, dict) else None

    if not isinstance(search, list) or len(search) != 1 or not isinstance(search[0], dict) \
            or search[0].get("type") != "TrixTextSearchAdapter":
        raise ValidationError("config.json is missing its Trix text-search adapter")
    adapter = search[0]
    if (uri(adapter.get("ixFilePath")), uri(adapter.get("ixxFilePath")), uri(adapter.get("metaFilePath"))) != TRIX_FILES:
        raise ValidationError("config.json Trix paths do not match the bundle contract")


def validate_bundle(path: Path) -> dict[str, Any]:
    """Check a finished bundle: inventory safety and sizes, the schema-3/4 manifest, and that config.json and
    local.template.jbrowse are exactly what the manifest implies. Hashes are creation provenance; payloads are
    not re-read. Legacy untracked additions are tolerated; mixed subtrees and skipped displays are strict."""
    root = Path(path)
    if not root.is_dir() or root.is_symlink():
        raise ValidationError("Bundle path must be a non-symlink directory")
    try:
        root = root.resolve(strict=True)
    except OSError as exc:
        raise ValidationError(f"Could not resolve bundle path: {exc}") from exc
    manifest = _read_manifest(_contained_regular_file(root, PurePosixPath("manifest.json"), context="manifest"))
    if not isinstance(manifest, dict) or manifest.get("schema") != "quickalign-bundle" \
            or type(manifest.get("schema_version")) is not int or manifest["schema_version"] not in (3, 4):
        raise ValidationError("Unsupported quickalign bundle manifest (expected schema_version 3 or 4)")
    mixed, skip = _manifest_state(manifest)
    seen = _inventory(root, manifest.get("files"))
    by_path = {record["path"]: record for record in manifest["files"]}
    annotation = manifest.get("annotation")
    annotated = annotation is not None
    required = set(BASE_FILES) | (set(ANNOTATION_FILES) | set(TRIX_FILES) if annotated else set())
    if not required <= seen:
        raise ValidationError(f"Required assets missing from manifest: {sorted(required - seen)}")
    if not annotated and any(name.startswith(("annotation/", "trix/")) for name in seen):
        raise ValidationError("Unannotated bundles must not contain annotation or Trix files")
    try:
        reference = manifest["reference"]
        if not isinstance(reference, dict) or not isinstance(reference.get("id"), str) \
                or not SAFE_TOKEN.fullmatch(reference["id"]):
            raise ValidationError("Manifest reference.id must be a safe nonempty identifier")
        contigs = {contig["name"]: contig["length"] for contig in reference["contigs"]}
        annotation_display = annotation["display_name"] if annotated else None
        if reference["files"] != list(REFERENCE_FILES) or (annotated and annotation != {
                "display_name": annotation_display, "track_id": ANNOTATION_TRACK_ID, "files": list(ANNOTATION_FILES)}):
            raise ValidationError("Manifest reference or annotation files do not match the bundle contract")
    except (KeyError, TypeError) as exc:
        raise ValidationError("Manifest reference or annotation is malformed") from exc
    if not contigs or not all(isinstance(name, str) and type(length) is int and length > 0
                              for name, length in contigs.items()):
        raise ValidationError("Manifest reference contigs are invalid")
    tracks = tracks_from_manifest(manifest)
    _check_track_state(tracks, mixed, skip)
    for group, track in zip(manifest["read_groups"], tracks, strict=True):
        if mixed:
            _check_mixed_record(track.mixed, track, reference["id"], contigs, root, by_path)
        if group != _read_group_record(track):
            raise ValidationError(f"Manifest read group {track.track_id} is inconsistent")
        if not set(track.files) <= seen:
            raise ValidationError(f"Track files missing from manifest: {track.track_id}")
    expected_policy = _policy_record(*_shared_policy(tracks))
    if manifest["schema_version"] == 4:
        expected_policy["skip_display_tracks"] = skip
    if manifest.get("display_policy") != expected_policy:
        raise ValidationError("Manifest display_policy is inconsistent with its read groups")
    expected_mixed = {name for track in tracks for name in track.files if name.startswith("mixed/")}
    if {name for name in seen if name.startswith("mixed/")} != expected_mixed:
        raise ValidationError("Manifest mixed files do not match enabled products")
    mixed_root = root / "mixed"
    actual_mixed = _subtree_files(mixed_root, "mixed")
    allowed_directories = {parent.as_posix() for name in expected_mixed
                           for parent in PurePosixPath(name).parents if parent.as_posix() not in (".", "mixed")}
    if mixed_root.exists() and any(path.is_dir() and f"mixed/{path.relative_to(mixed_root).as_posix()}"
                                  not in allowed_directories for path in mixed_root.rglob("*")):
        raise ValidationError("Unexpected bundle mixed product directories")
    if actual_mixed != expected_mixed:
        raise ValidationError("Bundle mixed files do not match enabled products")
    if skip and ((root / "alignments/display").exists() and any((root / "alignments/display").iterdir())
                 or any(name.startswith("alignments/display/") for name in seen)):
        raise ValidationError("Skipped bundle must not contain display files")
    if manifest.get("coverage_overlay_track_id") != OVERLAY_TRACK_ID:
        raise ValidationError("Manifest coverage_overlay_track_id is wrong")

    config = _read_json(root / "config.json", label="config.json", maximum=MAX_CONFIG_BYTES)
    if not isinstance(config, dict):
        raise ValidationError("config.json must contain an object")
    portable = dict(config)
    search = portable.pop("aggregateTextSearchAdapters", None)
    if portable != make_config(contigs, annotation_display, tracks):
        raise ValidationError("config.json does not match the manifest")
    if annotated:
        _check_trix(search)
    elif search is not None:
        raise ValidationError("Unannotated bundles must not configure text search")
    for uri in _config_uris(config):
        if _safe_relative(uri, context="config.json").as_posix() not in seen:
            raise ValidationError(f"Config asset missing from manifest: {uri}")
    template = _read_json(root / "local.template.jbrowse", label="local.template.jbrowse", maximum=MAX_CONFIG_BYTES)
    if template != _localize_config(config):
        raise ValidationError("Local template does not match localized portable config")
    return manifest


def check_inputs(inputs: dict) -> None:
    """Shared by both bundle CLIs: safe prefix, unique IDs, tracks in samplesheet order, a display policy."""
    _input_state(inputs)
    if not SAFE_TOKEN.fullmatch(inputs["prefix"]):
        raise ValidationError(f"Unsafe bundle prefix: {inputs['prefix']!r}")
    ids = [item["track_id"] for item in inputs["tracks"]]
    orders = [item["order"] for item in inputs["tracks"]]
    if not ids or len(set(ids)) != len(ids):
        raise ValidationError("A bundle needs at least one track and unique track IDs")
    if any(not isinstance(track_id, str) or not SAFE_TOKEN.fullmatch(track_id) for track_id in ids):
        raise ValidationError("Unsafe track ID in bundle inputs")
    reference = inputs.get("reference")
    if not isinstance(reference, dict) or not isinstance(reference.get("id"), str) \
            or not SAFE_TOKEN.fullmatch(reference["id"]):
        raise ValidationError("Bundle inputs reference.id must be a safe nonempty identifier")
    if ANNOTATION_TRACK_ID in ids:
        raise ValidationError(f"Track ID {ANNOTATION_TRACK_ID!r} is reserved for the annotation track")
    if orders != sorted(set(orders)):
        raise ValidationError("Tracks must arrive sorted by samplesheet order")
    _check_display_input_policy(inputs["run"])


def _check_display_input_policy(run: dict) -> None:
    targets = run.get("display_targets")
    if not isinstance(targets, list) or not targets or len(set(targets)) != len(targets) or any(
            type(target) is not int or target < 1 for target in targets):
        raise ValidationError("Bundle inputs need distinct positive integer run.display_targets")
    if type(run.get("display_ceiling")) is not int or run["display_ceiling"] <= max(targets):
        raise ValidationError("Bundle inputs run.display_ceiling must be an integer above every display target")
    if type(run.get("display_seed")) is not int or run["display_seed"] < 0:
        raise ValidationError("Bundle inputs run.display_seed must be a nonnegative integer")


def tracks_from_inputs(inputs: dict, levels: dict[str, tuple[DisplayLevel, ...]],
                       analyses: dict[str, str] | None = None) -> tuple[BundleTrack, ...]:
    _check_input_levels(inputs, levels)
    enabled, skip = _input_state(inputs)
    if set(analyses or {}) != ({item["track_id"] for item in inputs["tracks"]} if enabled else set()):
        raise ValidationError("Mixed products do not match enabled bundle tracks")
    return tuple(
        BundleTrack(item["track_id"], item["label"], item["technology"], item["layout"], item["read_names"][0],
                    item["read_names"][1] if len(item["read_names"]) > 1 else None, levels[item["track_id"]],
                    analysis=(analyses or {}).get(item["track_id"]))
        for item in inputs["tracks"]
    )


def config_from_inputs(inputs: dict, contigs: dict[str, int], levels: dict[str, tuple[DisplayLevel, ...]],
                       analyses: dict[str, str] | None = None) -> dict[str, Any]:
    """The portable config (without text search) implied by one bundle's inputs and display levels."""
    annotation = inputs["annotation"]
    return make_config(contigs, annotation["display_name"] if annotation else None, tracks_from_inputs(inputs, levels, analyses))


def _input_state(inputs: dict) -> tuple[bool, bool]:
    """Canonical input matrix: new fields are present together only in schema-4 states."""
    if not isinstance(inputs, dict) or not isinstance(inputs.get("run"), dict):
        raise ValidationError("Bundle inputs need an object and run metadata")
    return _feature_state(inputs, inputs["run"])


def _feature_state(value: dict, policy: dict) -> tuple[bool, bool]:
    has_mixed = "mixed_population" in value
    has_skip = "skip_display_tracks" in policy
    if not has_mixed and not has_skip:
        return False, False
    mixed = value.get("mixed_population")
    if not has_mixed or not has_skip or not isinstance(mixed, dict) or set(mixed) != {"enabled"} \
            or type(mixed["enabled"]) is not bool or type(policy["skip_display_tracks"]) is not bool:
        raise ValidationError("Mixed/skip state requires exact boolean mixed_population.enabled and skip_display_tracks")
    if not (mixed["enabled"] or policy["skip_display_tracks"]):
        raise ValidationError("Both false requires the canonical schema-3 state without mixed/skip fields")
    return mixed["enabled"], policy["skip_display_tracks"]


def _manifest_state(manifest: dict) -> tuple[bool, bool]:
    policy = manifest.get("display_policy")
    if not isinstance(policy, dict):
        raise ValidationError("Manifest display_policy must be an object")
    state = _feature_state(manifest, policy)
    if manifest["schema_version"] == 3 and ("mixed_population" in manifest or "skip_display_tracks" in policy):
        raise ValidationError("Schema 3 forbids mixed/skip fields")
    if manifest["schema_version"] == 4 and not any(state):
        raise ValidationError("Schema 4 requires mixed analysis or skipped displays")
    if manifest["schema_version"] == 4:
        run = manifest.get("run")
        if not isinstance(run, dict) or type(run.get("skip_display_tracks")) is not bool \
                or run["skip_display_tracks"] != state[1]:
            raise ValidationError("Schema 4 run.skip_display_tracks must be a boolean matching display_policy.skip_display_tracks")
    return state


def _check_input_levels(inputs: dict, levels: dict[str, tuple[DisplayLevel, ...]]) -> None:
    _, skip = _input_state(inputs)
    _check_display_input_policy(inputs["run"])
    targets = inputs["run"]["display_targets"]
    if set(levels) != {item["track_id"] for item in inputs["tracks"]}:
        raise ValidationError("Display levels do not match input tracks")
    for track_id, records in levels.items():
        if [level.target for level in records] != targets:
            raise ValidationError("Display levels do not match ordered targets")
        for level in records:
            _check_level(level)
            if level.track_id != track_id or (level.ceiling, level.seed) != (
                    inputs["run"]["display_ceiling"], inputs["run"]["display_seed"]):
                raise ValidationError("Display levels disagree with bundle policy")
            if (level.status == "skipped") != skip:
                raise ValidationError("Display skipped status disagrees with skip_display_tracks")
        if len({level.source for level in records}) != 1:
            raise ValidationError("Display levels disagree on source density")


def _check_track_state(tracks: tuple[BundleTrack, ...], mixed: bool, skip: bool) -> None:
    for track in tracks:
        if not isinstance(track.track_id, str) or not SAFE_TOKEN.fullmatch(track.track_id) \
                or track.track_id == ANNOTATION_TRACK_ID:
            raise ValidationError("Unsafe or reserved manifest track ID")
        if (track.analysis is not None) != mixed or any((level.status == "skipped") != skip for level in track.levels):
            raise ValidationError("Read group mixed/skipped state disagrees with bundle state")


def _exact_keys(value: Any, keys: set[str], where: str) -> None:
    if not isinstance(value, dict) or set(value) != keys:
        raise ValidationError(f"{where} has missing or unknown fields")


def _check_policy(policy: Any, kind: str) -> None:
    constants = {"exclude_flags": 1796}
    ranges = {"min_mapping_quality": (0, 255), "min_base_quality": (1, 93)}
    if kind == "caller":
        constants.update(mode="pooled-continuous", use_best_n_alleles=0, haplotype_length=3,
                         coverage_limit=None, overlap_policy="freebayes_native", read_group_policy="track_id")
        ranges.update(min_depth=(1, 2147483647), min_alt_count=(1, 2147483647), min_alt_strand=(0, 2147483647))
        keys = set(constants) | set(ranges) | {"min_alt_fraction"}
    else:
        constants.update(max_depth_argument=0, baq=False, count_orphans=True, reverse_del=True,
                         overlap_policy="htslib_1.22.1_proper_pair_adjustment", positions="all_reference_positions",
                         fraction_denominator="acgt_depth")
        keys = set(constants) | set(ranges)
    _exact_keys(policy, keys, f"{kind} policy")
    for key, value in constants.items():
        if type(policy[key]) is not type(value) or policy[key] != value:
            raise ValidationError(f"Invalid {kind} policy {key}")
    for key, (low, high) in ranges.items():
        if type(policy[key]) is not int or not low <= policy[key] <= high:
            raise ValidationError(f"Invalid {kind} policy {key}")
    if kind == "caller" and (not isinstance(policy["min_alt_fraction"], str) or not re.fullmatch(
            r"(0\.[0-9]{0,11}[1-9]|1)", policy["min_alt_fraction"])):
        raise ValidationError("Caller min_alt_fraction must be a canonical decimal string")


def _command_program_arguments(argv: list[str]) -> set[int]:
    """Locate awk/sed program literals, without evaluating or attempting to validate their code."""
    if argv[0] not in ("awk", "gawk", "mawk", "sed", "gsed"):
        return set()
    programs = set()
    supplied_program = False
    index = 1
    while index < len(argv):
        arg = argv[index]
        if arg in ("-e", "--expression", "--source"):
            if index + 1 < len(argv):
                programs.add(index + 1)
            supplied_program = True
            index += 2
            continue
        if arg.startswith(("--expression=", "--source=")) or (arg.startswith("-e") and len(arg) > 2):
            programs.add(index)
            supplied_program = True
        elif arg in ("-f", "--file"):
            supplied_program = True
            index += 2
            continue
        elif arg.startswith("--file=") or (arg.startswith("-f") and len(arg) > 2):
            supplied_program = True
        elif argv[0] in ("awk", "gawk", "mawk") and arg in ("-F", "-v", "--field-separator", "--assign"):
            index += 2
            continue
        elif not arg.startswith("-") and not supplied_program:
            programs.add(index)
            supplied_program = True
        index += 1
    # A bare absolute path is still suspicious in a program slot. Exempt recognizable program text only.
    return {index for index in programs if re.search(r"\s|[{};$]", argv[index])
            or re.search(r"(?:^|=|^-e)/.+/(?:[a-z]*)$", argv[index])}


def _check_command_paths(argv: list[str]) -> None:
    """Heuristic provenance guard for path tokens; effective execution enforcement belongs to A/B.

    Legitimate awk/sed program text is not a filename. File arguments and option values (including
    --out=/absolute and -o/absolute) must remain relative and contain no parent traversal.
    """
    programs = _command_program_arguments(argv)
    for index, arg in enumerate(argv):
        if index in programs:
            continue
        value = arg
        if arg.startswith("-") and "=" in arg:
            value = arg.partition("=")[2]
        elif re.match(r"^-[A-Za-z](?:[/\\]|\.\.(?:[/\\]|$)|[A-Za-z]:[/\\])", arg):
            value = arg[2:]
        value = value.strip("\"'")
        if value.startswith(("/", "\\\\")) or re.match(r"^[A-Za-z]:[/\\]", value) \
                or ".." in value.replace("\\", "/").split("/") or value in ("…", "..."):
            raise ValidationError("Product commands must use literal relative paths")


def _check_product(metadata: Any, kind: str, *, reference_id: str, track_id: str,
                   technology: str, layout: str, contigs: dict[str, int]) -> set[str]:
    keys = {"schema", "schema_version", "kind", "reference_id", "track_id", "technology", "layout", "source",
            "policy", "tools", "commands", "counts", "status", "files"}
    if kind == "composition":
        keys.add("fraction_status")
    _exact_keys(metadata, keys, f"{kind} analysis.json")
    identity = {"schema": "quickalign-mixed-product", "schema_version": 1, "kind": kind,
                "reference_id": reference_id, "track_id": track_id, "technology": technology, "layout": layout,
                "source": "canonical_full_bam"}
    if any(type(metadata[key]) is not type(value) or metadata[key] != value for key, value in identity.items()):
        raise ValidationError(f"{kind} product assignment/schema/source mismatch")
    _check_policy(metadata["policy"], kind)
    counts = metadata["counts"]
    count_keys = ({"native_records", "native_alts", "accepted_alts"} if kind == "caller" else
                  {"reference_positions", "acgt_positions", "pileup_observations", "acgt_observations"})
    _exact_keys(counts, count_keys, f"{kind} counts")
    if any(type(counts[key]) is not int or counts[key] < 0 for key in count_keys):
        raise ValidationError(f"Invalid {kind} counts")
    files = CALLER_FILES if kind == "caller" else COMPOSITION_FILES
    if kind == "caller":
        if not counts["accepted_alts"] <= counts["native_alts"] or counts["native_records"] > counts["native_alts"] \
                or (counts["native_records"] == 0) != (counts["native_alts"] == 0):
            raise ValidationError("Inconsistent caller counts")
        expected_status = "complete" if counts["accepted_alts"] else "no_accepted_variants"
        if metadata["status"] != expected_status:
            raise ValidationError("Caller status disagrees with accepted counts")
    else:
        if metadata["status"] != "complete" or metadata["fraction_status"] not in ("available", "no_usable_bases"):
            raise ValidationError("Invalid composition status")
        if counts["reference_positions"] != sum(contigs.values()) or counts["acgt_positions"] > counts["reference_positions"] \
                or counts["acgt_observations"] > counts["pileup_observations"] \
                or counts["acgt_observations"] < counts["acgt_positions"] \
                or (counts["acgt_positions"] == 0) != (counts["acgt_observations"] == 0):
            raise ValidationError("Inconsistent composition counts")
        if (metadata["fraction_status"] == "available") != (counts["acgt_positions"] > 0):
            raise ValidationError("Composition fraction status disagrees with counts")
        if metadata["fraction_status"] == "available":
            files = files | FRACTION_FILES
    records = metadata["files"]
    if not isinstance(records, list):
        raise ValidationError("Product files must be an array")
    paths = []
    for record in records:
        _exact_keys(record, {"path", "size", "sha256"}, "Product file record")
        name = _safe_relative(record["path"], context="product files").as_posix()
        if name != record["path"] or name not in files or type(record["size"]) is not int or record["size"] < 0 \
                or not isinstance(record["sha256"], str) or not re.fullmatch(r"[0-9a-f]{64}", record["sha256"]):
            raise ValidationError("Invalid product file record")
        paths.append(name)
    if paths != sorted(files):
        raise ValidationError("Product file allowlist/cardinality/order mismatch")
    tools = metadata["tools"]
    if not isinstance(tools, list) or not tools:
        raise ValidationError("Product tools must be a nonempty array")
    identities = []
    for tool in tools:
        _exact_keys(tool, {"name", "version", "image"}, "Product tool")
        if any(not isinstance(tool[key], str) or not tool[key].strip() for key in tool):
            raise ValidationError("Invalid product tool strings")
        if tool["image"] not in {image for version, image in MIXED_PINS.values()} | {"localhost/quickalign-utils:0.1.0"}:
            raise ValidationError("Unexpected mixed tool image pin")
        if tool["name"] in ("python", "python3"):
            if tool["image"] != "localhost/quickalign-utils:0.1.0" \
                    or not re.fullmatch(r"3\.[0-9]+\.[0-9]+", tool["version"]):
                raise ValidationError("Invalid utility tool pin")
        elif tool["name"] in MIXED_TOOL_ALIASES and (tool["version"], tool["image"]) != \
                MIXED_PINS[MIXED_TOOL_ALIASES[tool["name"]]]:
            raise ValidationError("Unexpected mixed tool version/image pin")
        identities.append((tool["name"], tool["image"]))
    required_images = {MIXED_PINS[name][1] for name in (
        "samtools", "htslib", "freebayes" if kind == "caller" else "bedGraphToBigWig")}
    required_images.add("localhost/quickalign-utils:0.1.0")
    if identities != sorted(set(identities)) or {image for name, image in identities} != required_images:
        raise ValidationError("Product tool allowlist/cardinality/order mismatch")
    commands = metadata["commands"]
    if not isinstance(commands, list) or not commands:
        raise ValidationError("Product commands must be a nonempty array")
    stages = (["SAMTOOLS_CALLING_INPUT", "FREEBAYES_CALL", "FREEBAYES_SUMMARY", "HTSLIB_CALLED_VARIANTS", "FREEBAYES_PRODUCTS"]
              if kind == "caller" else ["SAMTOOLS_COMPOSITION_PILEUP", "COMPOSITION_SUMMARY", "HTSLIB_COMPOSITION_COUNTS",
                                       "UCSC_COMPOSITION_BIGWIG", "COMPOSITION_PRODUCTS"])
    previous = -1
    for command in commands:
        _exact_keys(command, {"stage", "argv"}, "Product command")
        argv = command["argv"]
        if command["stage"] not in stages or stages.index(command["stage"]) < previous \
                or not isinstance(argv, list) or not argv or any(not isinstance(arg, str) or not arg or "\x00" in arg
                                                               for arg in argv):
            raise ValidationError("Invalid product command/order")
        _check_command_paths(argv)
        previous = stages.index(command["stage"])
    if {command["stage"] for command in commands} != set(stages):
        raise ValidationError("Product commands are missing pipeline stages")
    return files


def _product_entry(track_id: str, kind: str, metadata: dict) -> dict:
    directory = f"mixed/{track_id}/{kind}"
    return {"directory": directory, "metadata_file": f"{directory}/analysis.json", "metadata": metadata}


def _mixed_ids(track_id: str, composition: dict) -> dict:
    return {"variants": f"{track_id}:variants", "composition_depth": f"{track_id}:composition-depth",
            "composition": f"{track_id}:composition" if composition["fraction_status"] == "available" else None}


def _subtree_files(directory: Path, prefix: str) -> set[str]:
    if not directory.exists():
        return set()
    if directory.is_symlink() or not directory.is_dir():
        raise ValidationError(f"Unsafe product subtree: {prefix}")
    files = set()
    for path in directory.rglob("*"):
        mode = path.lstat().st_mode
        if stat.S_ISLNK(mode) or not (stat.S_ISREG(mode) or stat.S_ISDIR(mode)):
            raise ValidationError(f"Unsafe entry in product subtree: {path}")
        if stat.S_ISREG(mode):
            files.add(f"{prefix}/{path.relative_to(directory).as_posix()}")
    return files


def products_from_dirs(inputs: dict, contigs: dict[str, int], caller_dir: Path | None = None,
                       composition_dir: Path | None = None) -> dict[str, str]:
    """Read exact producer folders. Nextflow may symlink the top-level staged directory only."""
    enabled, _ = _input_state(inputs)
    result: dict[str, dict] = {item["track_id"]: {} for item in inputs["tracks"]} if enabled else {}
    for kind, root in (("caller", caller_dir), ("composition", composition_dir)):
        if root is not None and (root.is_symlink() or (root.exists() and not root.is_dir())):
            raise ValidationError(f"Unsafe staged {kind} root")
        entries = sorted(root.iterdir()) if root is not None and root.is_dir() else []
        expected = {f'{item["track_id"]}.{kind}' for item in inputs["tracks"]} if enabled else set()
        if {entry.name for entry in entries} != expected:
            raise ValidationError(f"Staged {kind} product directories do not match enabled assignments")
        for item in inputs["tracks"] if enabled else []:
            directory = root / f'{item["track_id"]}.{kind}'
            if not directory.is_dir():
                raise ValidationError("Staged product must be a directory")
            # The directory is the staging boundary. Its contents must be producer-owned regular files.
            directory = directory.resolve(strict=True)
            metadata_path = _contained_regular_file(directory, PurePosixPath("analysis.json"), context=kind)
            metadata = _read_json(metadata_path, label=f"{kind} analysis.json", maximum=MAX_MANIFEST_BYTES)
            files = _check_product(metadata, kind, reference_id=inputs["reference"]["id"], track_id=item["track_id"],
                                   technology=item["technology"], layout=item["layout"], contigs=contigs)
            if {path.name for path in directory.iterdir()} != files | {"analysis.json"}:
                raise ValidationError("Staged product file allowlist mismatch")
            for record in metadata["files"]:
                payload = _contained_regular_file(directory, PurePosixPath(record["path"]), context=kind)
                if payload.stat().st_size != record["size"] or _sha256(payload) != record["sha256"]:
                    raise ValidationError("Staged product size/hash mismatch")
            result[item["track_id"]][kind] = _product_entry(item["track_id"], kind, metadata)
    return {track_id: json.dumps({**products, "tracks": _mixed_ids(track_id, products["composition"]["metadata"])}, sort_keys=True)
            for track_id, products in result.items()}


def _mixed_source(track_id: str, inventory: dict[str, dict]) -> dict:
    if f"alignments/{track_id}.bam" not in inventory or REFERENCE_FILES[0] not in inventory:
        raise ValidationError("Mixed source files missing from bundle inventory")
    return {key: {"path": path, "sha256": inventory[path]["sha256"]} for key, path in (
        ("bam", f"alignments/{track_id}.bam"), ("reference", REFERENCE_FILES[0]))}


def _check_mixed_record(record: Any, track: BundleTrack, reference_id: str, contigs: dict[str, int], root: Path,
                        inventory: dict[str, dict]) -> None:
    _exact_keys(record, {"source", "caller", "composition", "tracks"}, "Read group mixed_population")
    if record["source"] != _mixed_source(track.track_id, inventory):
        raise ValidationError("Mixed source links do not match canonical BAM/reference inventory")
    for kind in ("caller", "composition"):
        entry = record[kind]
        _exact_keys(entry, {"directory", "metadata_file", "metadata"}, "Mixed product entry")
        if entry != _product_entry(track.track_id, kind, entry["metadata"]):
            raise ValidationError("Mixed product paths do not match assignment")
        _check_product(entry["metadata"], kind, reference_id=reference_id, track_id=track.track_id,
                       technology=track.technology, layout=track.layout, contigs=contigs)
        path = _contained_regular_file(root, PurePosixPath(entry["metadata_file"]), context="mixed metadata")
        if _read_json(path, label="analysis.json", maximum=MAX_MANIFEST_BYTES) != entry["metadata"]:
            raise ValidationError("Copied mixed metadata does not equal embedded metadata")
        for file in entry["metadata"]["files"]:
            name = f'{entry["directory"]}/{file["path"]}'
            if inventory.get(name) != {**file, "path": name}:
                raise ValidationError("Mixed product size/hash disagrees with bundle inventory")
    if record["tracks"] != _mixed_ids(track.track_id, record["composition"]["metadata"]):
        raise ValidationError("Mixed track IDs/status disagree with products")


def _mixed_config(track: BundleTrack) -> list[dict]:
    analysis = track.mixed
    caller = analysis["caller"]["directory"]
    composition = analysis["composition"]["directory"]
    common = {"assemblyNames": [ASSEMBLY], "category": ["Mixed population", track.technology.title(), track.label]}
    variants = {**common, "type": "VariantTrack", "trackId": analysis["tracks"]["variants"],
                "name": f"{track.label} · accepted variant observations (FreeBayes)",
                "adapter": {"type": "VcfTabixAdapter", "vcfGzLocation": _location(f"{caller}/accepted.vcf.gz"),
                            "index": {"indexType": "TBI", "location": _location(f"{caller}/accepted.vcf.gz.tbi")}},
                "displays": [{"type": "LinearVariantDisplay",
                              "displayId": f'{analysis["tracks"]["variants"]}-LinearVariantDisplay',
                              "renderer": {"type": "CanvasFeatureRenderer", "showLabels": True,
                                           "showDescriptions": True, "displayMode": "normal",
                                           "labels": {
                                               "name": "jexl:get(feature,'REF') + '→' + get(feature,'ALT')[0] + ' · ALT ' + round(get(feature,'INFO').QA_AF[0] * 1000) / 10 + '%'",
                                               "description": "jexl:'AO/DP ' + get(feature,'INFO').QA_AO[0] + '/' + get(feature,'INFO').QA_DP[0]",
                                               "nameColor": "#222222", "descriptionColor": "#555555"}}}]}
    tracks = [variants]
    if analysis["tracks"]["composition"] is not None:
        track_id = analysis["tracks"]["composition"]
        tracks.append({**common, "type": "MultiQuantitativeTrack", "trackId": track_id,
                       "name": f"{track.label} · A/C/G/T fractions (full BAM, filtered)",
                       "adapter": {"type": "MultiWiggleAdapter", "subadapters": [
                           {"type": "BigWigAdapter", "name": base, "bigWigLocation": _location(f"{composition}/{base}.bw")}
                           for base in "ACGT"]},
                       "displays": [{"type": "MultiLinearWiggleDisplay", "displayId": f"{track_id}-MultiLinearWiggleDisplay",
                                     "defaultRendering": "multiline", "minScore": 0, "maxScore": 1, "scaleType": "linear"}]})
    tracks.append({**common, "type": "QuantitativeTrack", "trackId": analysis["tracks"]["composition_depth"],
                   "name": f"{track.label} · composition ACGT depth (full BAM, filtered)",
                   "adapter": {"type": "BigWigAdapter", "bigWigLocation": _location(f"{composition}/depth.bw")}})
    return tracks
