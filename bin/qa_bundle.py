#!/usr/bin/env python3
"""quickalign bundle contract, manifest schema 5 (standard library only).

A bundle holds one reference and, per read group, the full BAM, one or more full-data coverage BigWigs and zero or more
sampled display BAMs (README.md, "Outputs" and "Display tracks and coverage"); none with --skip_display_tracks,
whose levels are recorded as "skipped". This module writes config.json, manifest.json and the READMEs, and
validates a finished bundle. Schemas 1 and 2 (quickalign 0.1.0 parity) were retired in issue #2.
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

from qa_common import RESERVED_TRACK_IDS, SAFE_TOKEN, WINDOW_BP, WINDOW_STEP_BP, ValidationError, level_tag
from qa_scale_coverage import check_scale_factor, qualifying_reads

SCHEMA_VERSION = 5
MAX_MANIFEST_BYTES = 16 * 1024 * 1024
MAX_CONFIG_BYTES = 16 * 1024 * 1024
ASSEMBLY = "assembly"
REFERENCE_TRACK_ID = "assembly-ReferenceSequenceTrack"
ANNOTATION_TRACK_ID = "annotation"
OVERLAY_TRACK_ID = "overlay:coverage"   # The read-group ID allocator reserves the overlay prefix.
STRANDED_OVERLAY_TRACK_ID = "overlay:coverage-stranded"
COVERAGE_FORMS = {
    "unstranded": "coverage",
    "stranded": "coverage-stranded",
    "unstranded_scaled": "coverage-scaled",
    "stranded_scaled": "coverage-stranded-scaled",
}
LOCAL_ROOT_TOKEN = "__QUICKALIGN_BUNDLE_ROOT__"
TEXT_ATTRIBUTES = "Name,ID,gene,gene_name,locus_tag,Alias"
REFERENCE_FILES = ("reference/assembly.fasta", "reference/assembly.fasta.fai")
ANNOTATION_FILES = ("annotation/features.gff3.gz", "annotation/features.gff3.gz.tbi")
TRIX_FILES = ("trix/assembly.ix", "trix/assembly.ixx", "trix/assembly_meta.json")
RESOLVERS = ("resolve-local.sh", "resolve-local.ps1", "resolve-local.cmd")
BASE_FILES = ("config.json", "README.html", "README.txt", "local.template.jbrowse", *RESOLVERS, *REFERENCE_FILES)
COVERAGE_FLAG_FILTER = 1796   # mosdepth --flag in modules/local/mosdepth/main.nf
BIGWIG_PRECISION = "BigWig stores binary32 scores. Integer depths above 2^24 (16,777,216) can round."
STRAND_INTEGER_EQUALITY = "The counting seam always preserves plus + |minus| = unstranded exactly in integers."
STRANDED_DEPTH_EQUALITY = (
    f"{STRAND_INTEGER_EQUALITY} "
    "In published raw BigWigs the equality is exact at loci with unstranded depth at most 2^24."
)
SCALED_PRECISION = (
    "Each stored score is depth x 10^6 / N, rounded to binary64 and then to the binary32 BigWig stores. "
    "For N < 2^29 reads this is the binary32 nearest the exact quotient. Scaled plus, minus and unstranded "
    "scores are rounded independently, so plus + |minus| matches unstranded only to binary32 precision."
)
SCALING_UNIT = "depth per million mapped reads"
SCALING_METHOD = (
    "N counts primary mapped QC-passing nonduplicate read records in this reference's BAM for this read group "
    "(exclude flags 3844). A pair with both ends qualifying contributes two. Depth excludes flags 1796 and can "
    "include supplementary alignments. One denominator serves the total and both signs. The factor is informational. "
    "Zero qualifying records produce zero scaled depth. "
    "This scaling does not correct for rRNA or other composition effects."
)
SUPPLIED_UNIT = "depth × supplied scale factor"
SUPPLIED_METHOD = (
    "Each raw depth is multiplied by a scale factor that the user supplied for this read group and reference. "
    "It replaces depth-per-million scaling. quickalign does not derive or check it. One factor serves the total and both signs."
)
SUPPLIED_PRECISION = (
    "Each stored score is depth x the supplied factor, rounded to binary64 and then to the binary32 BigWig stores. "
    "Scaled plus, minus and unstranded scores are rounded independently, so plus + |minus| matches unstranded "
    "only to binary32 precision."
)
COVERAGE_SEMANTICS = (
    "mosdepth CIGAR-aligned bases from the full BAM, excluding unmapped, secondary, QC-fail and duplicate "
    "records (flag 1796). Eligible supplementary records count individually. The pinned version corrects "
    "overlaps between eligible primary proper mates on the same contig, with a known undercount beyond the "
    "shorter mate in contained pairs. Nonproper mate overlaps count twice. A deletion contributes zero bases "
    "from that read, and the other mate can still cover it."
)
STRAND_METHODS = json.loads(Path(__file__).with_name("qa_strand_methods.json").read_text(encoding="utf-8"))
DENSITY_COUNT = ("records overlapping the window, every flag, including placed unmapped records "
                 "(one-pass BAM scan; equals samtools view -c over the window)")
SAMPLING_METHOD = (
    "samtools view --subsample-seed SEED --subsample P, with P = target / densest window count: selection hashes the "
    "read name, so every record of a template is kept or dropped together, and levels sampled with one seed are nested"
)
TOO_DENSE = " — dense regions will not render; use a display track"
SKIPPED_TOO_DENSE = " — dense regions will not render; sampled display tracks disabled; use coverage"
# A read group's manifest "preset": --illumina_aligner picks the Illumina one, Nanopore has only one.
ILLUMINA_PRESETS = {"minimap2": "minimap2 sr -B4", "bwa-mem2": "bwa-mem2 mem"}
NANOPORE_PRESET = "minimap2 map-ont"
LEVEL_FIELDS = ("track_id", "status", "target", "ceiling", "seed",
                "source_contig", "source_start", "source_end", "source_count")
BUILT_FIELDS = ("probability", "display_records", "display_contig", "display_start", "display_end", "display_count")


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


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    """json.loads keeps the last of two equal keys, so a duplicate could hide a value from every check here."""
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON field {key!r}")
        result[key] = value
    return result


def _read_json(path: Path, *, label: str, maximum: int) -> Any:
    try:
        if path.stat().st_size > maximum:
            raise ValidationError(f"{label} exceeds the {maximum}-byte limit")
        with path.open("rb") as stream:
            payload = stream.read(maximum + 1)
        if len(payload) > maximum:
            raise ValidationError(f"{label} exceeds the {maximum}-byte limit")
        return json.loads(payload.decode("utf-8"), object_pairs_hook=_unique_object)
    except ValidationError:
        raise
    except (OSError, UnicodeDecodeError, ValueError, RecursionError) as exc:
        raise ValidationError(f"{label} is not valid bounded UTF-8 JSON without duplicate fields: {exc}") from exc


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
    """One --display_targets value for one track, as SAMTOOLS_DISPLAY and DISPLAY_LEVEL recorded it, or as
    DISPLAY_SKIPPED did under --skip_display_tracks."""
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
class CoverageProducts:
    track_id: str
    forms: tuple[str, ...]
    strand_method: str
    strandedness: str
    scale_factor: float | None

    @property
    def scaling_unit(self) -> str:
        return SCALING_UNIT if self.scale_factor is None else SUPPLIED_UNIT

    def files_for(self, form: str) -> tuple[str, ...]:
        base = "coverage/scaled" if form.endswith("_scaled") else "coverage"
        directories = ("plus/", "minus/") if form.startswith("stranded") else ("",)
        return tuple(f"{base}/{directory}{self.track_id}.bw" for directory in directories)

    @property
    def files(self) -> tuple[str, ...]:
        return tuple(path for form in self.forms for path in self.files_for(form))

    def record(self) -> dict[str, Any]:
        result = {}
        for form in self.forms:
            signed = form.startswith("stranded")
            scaled = form.endswith("_scaled")
            precision = BIGWIG_PRECISION
            if scaled:
                precision = SCALED_PRECISION if self.scale_factor is None else SUPPLIED_PRECISION
            semantics = [COVERAGE_SEMANTICS, precision]
            if signed:
                semantics = ([COVERAGE_SEMANTICS, STRAND_INTEGER_EQUALITY, precision] if scaled
                             else [*semantics, STRANDED_DEPTH_EQUALITY])
            record = {"track_id": f"{self.track_id}:{COVERAGE_FORMS[form]}", "tool": "mosdepth",
                      "flag_filter": COVERAGE_FLAG_FILTER, "semantics": " ".join(semantics)}
            if signed:
                plus, minus = self.files_for(form)
                record.update(plus_file=plus, minus_file=minus, strand_method=self.strand_method,
                              strand_recipe={**STRAND_METHODS[self.strand_method],
                                             "selected_library": self.strandedness})
            else:
                record["file"], = self.files_for(form)
            result[form] = record
        return result


def _coverage_policy(run: Any) -> tuple[str, str, str]:
    if not isinstance(run, dict):
        raise ValidationError("Bundle run needs illumina_aligner and coverage options")
    direction, mode = run.get("strandedness"), run.get("stranded_coverage")
    if direction not in ("none", "forward", "reverse"):
        raise ValidationError("Bundle run.strandedness must be none, forward or reverse")
    if mode not in ("off", "add", "replace"):
        raise ValidationError("Bundle run.stranded_coverage must be off, add or replace")
    if direction == "none" and mode != "off":
        raise ValidationError("Bundle run.stranded_coverage add or replace needs run.strandedness forward or reverse")
    scale = run.get("scaled_coverage")
    if scale not in ("off", "add", "replace"):
        raise ValidationError("Bundle run.scaled_coverage must be off, add or replace")
    return direction, mode, scale


def _coverage_products(track_id: str, technology: str, layout: str, method: Any, scale_factor: Any,
                       policy: tuple[str, str, str]) -> CoverageProducts:
    direction, mode, scale = policy
    if scale_factor is not None:
        if scale == "off":
            raise ValidationError(f"Read group {track_id}: scale_factor requires scaled_coverage add or replace")
        scale_factor = check_scale_factor(scale_factor, f"Read group {track_id}")
    signed = technology == "illumina" and mode != "off"
    if signed:
        if not isinstance(method, str) or method not in STRAND_METHODS or layout not in STRAND_METHODS[method]["layouts"]:
            raise ValidationError(f"Read group {track_id} needs a valid strand_method for layout {layout}")
    elif method != "":
        raise ValidationError(f"Read group {track_id} requires an empty strand_method for unstranded coverage")
    unstranded = not signed or mode == "add"
    forms = tuple(form for form in COVERAGE_FORMS
                  if (signed if form.startswith("stranded") else unstranded)
                  and (scale != "off" if form.endswith("_scaled") else scale != "replace"))
    return CoverageProducts(track_id, forms, method, direction, scale_factor)


def _check_scale_factors(factors: Iterable[float | None]) -> None:
    if len({factor is None for factor in factors}) > 1:
        raise ValidationError("A supplied scale_factor is required for all read groups in the bundle")


@dataclass(frozen=True)
class BundleTrack:
    track_id: str
    label: str
    technology: str
    layout: str
    read1: str
    read2: str | None
    levels: tuple[DisplayLevel, ...]
    preset: str                      # aligner and preset that made the full BAM (ILLUMINA_PRESETS, NANOPORE_PRESET)
    coverage: CoverageProducts
    mapped: int = 0
    total: int = 0
    n: int | None = None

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
    def skipped(self) -> bool:
        return self.levels[0].status == "skipped"

    @property
    def default_track_id(self) -> str | None:
        """The alignment track the default view opens. With display tracks skipped, that is the full BAM only where
        a sampled run would have opened it too (densest window at or below the first target); otherwise None, so
        a possibly huge full BAM never stands in for the display track that was not built."""
        first = self.levels[0]
        if first.status == "built":
            return first.display_track_id
        if first.status == "skipped" and first.source.count > first.target:
            return None
        return self.track_id

    @property
    def full_files(self) -> tuple[str, str, str]:
        return (f"alignments/{self.track_id}.bam", f"alignments/{self.track_id}.bam.bai",
                f"alignments/{self.track_id}.flagstat.txt")

    @property
    def files(self) -> tuple[str, ...]:
        return (*self.full_files, *self.coverage.files, *(name for level in self.built for name in level.files))


def _check_window(window: Window, where: str) -> None:
    if not isinstance(window.contig, str) or not window.contig or window.start < 0 or window.end <= window.start \
            or window.count < 0:
        raise ValidationError(f"Invalid density window in {where}")


def _check_level(level: DisplayLevel) -> None:
    if not isinstance(level.track_id, str) or not SAFE_TOKEN.fullmatch(level.track_id):
        raise ValidationError(f"Unsafe track ID in display level: {level.track_id!r}")
    if any(type(value) is not int for value in (level.target, level.ceiling, level.seed)):
        raise ValidationError(f"A display level of {level.track_id} has a non-integer target, ceiling or seed")
    where = f"display level {level.tag} of {level.track_id}"
    if level.target < 1 or level.ceiling <= level.target or level.seed < 0:
        raise ValidationError(f"Invalid target, ceiling or seed in {where}")
    _check_window(level.source, where)
    if level.status in ("not_needed", "skipped"):
        if level.status == "not_needed" and level.source.count > level.target:
            raise ValidationError(f"{where} is marked not needed but its densest window is above the target")
        if (level.probability, level.records, level.display) != (None, None, None):
            raise ValidationError(f"{where} is marked {level.status.replace('_', ' ')} but has sampling results")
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
    """Parse a DISPLAY_LEVEL or DISPLAY_SKIPPED level record (key<TAB>value lines)."""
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
    """The staged levels of one bundle; they must carry the bundle's own ceiling, seed and skip state."""
    texts = [path.read_text(encoding="utf-8") for path in sorted(Path(directory).glob("*.level.tsv"))]
    run = inputs["run"]
    levels = load_levels(texts, [item["track_id"] for item in inputs["tracks"]], run["display_targets"])
    for level in (level for records in levels.values() for level in records):
        where = f"Display level {level.tag} of {level.track_id}"
        if (level.ceiling, level.seed) != (run["display_ceiling"], run["display_seed"]):
            raise ValidationError(f"{where} was made with a different ceiling or seed than this bundle's")
        if (level.status == "skipped") != run["skip_display_tracks"]:
            raise ValidationError(f"{where} is {level.status} but run.skip_display_tracks is "
                                  f"{str(run['skip_display_tracks']).lower()}")
    return levels


def _alignments_track(track_id: str, name: str, category: list[str], metadata: dict[str, Any], bam: str) -> dict[str, Any]:
    return {
        "type": "AlignmentsTrack", "trackId": track_id, "name": name, "assemblyNames": [ASSEMBLY],
        "category": category, "metadata": metadata,
        "adapter": {"type": "BamAdapter", "bamLocation": _location(bam),
                    "index": {"indexType": "BAI", "location": _location(f"{bam}.bai")}},
    }


def _overlay_ids(tracks: tuple[BundleTrack, ...]) -> dict[str, str]:
    return {form: f"overlay:{suffix}" for form, suffix in COVERAGE_FORMS.items()
            if (any if form.startswith("stranded") else all)(form in track.coverage.forms for track in tracks)}


def _bigwig(name: str, path: str) -> dict[str, Any]:
    return {"type": "BigWigAdapter", "name": name, "bigWigLocation": _location(path)}


def _legend_name(text: str) -> str:
    # JBrowse 4.3.0 measures multiline legends at 8 px and draws them at 12 px.
    return text + " " * len(text)


def series(track: BundleTrack, form: str, *, group: str | None = None) -> list[dict[str, Any]]:
    name = track.name if group is None else f"{track.label} · {group}"
    if form.startswith("stranded"):
        if track.coverage.strand_method:
            return [_bigwig(_legend_name(f"{sign} {name}"), path)
                    for sign, path in zip(("+", "−"), track.coverage.files_for(form), strict=True)]
        unsigned = "unstranded_scaled" if form.endswith("_scaled") else "unstranded"
        return [_bigwig(_legend_name(f"± {name}"), track.coverage.files_for(unsigned)[0])]
    return [_bigwig(name if group is None else _legend_name(name), track.coverage.files_for(form)[0])]


def _coverage_overlay(track_id: str, name: str, category: list[str], series: list[dict[str, Any]],
                      *, signed: bool = False) -> dict[str, Any]:
    display = {"type": "MultiLinearWiggleDisplay", "displayId": f"{track_id}-MultiLinearWiggleDisplay",
               "defaultRendering": "multiline"}
    if signed:
        display["scaleType"] = "linear"
    return {"type": "MultiQuantitativeTrack", "trackId": track_id, "name": name, "assemblyNames": [ASSEMBLY],
            "category": category, "adapter": {"type": "MultiWiggleAdapter", "subadapters": series},
            "displays": [display]}


def _grouped_overlay(overlay: dict[str, Any], by_id: dict[str, BundleTrack]) -> dict[str, Any]:
    members = overlay["members"]
    tracks = tuple(by_id[member["track_id"]] for member in members)
    form = list(_overlay_ids(tracks))[-1]
    signed = form.startswith("stranded")
    name = overlay["name"] + (" · stranded coverage" if signed else " · coverage")
    if form.endswith("_scaled"):
        name += f" · {tracks[0].coverage.scaling_unit}"
    sources = [
        {**source, "group": member["group"], "color": member["color"]}
        for track, member in zip(tracks, members, strict=True)
        for source in series(track, form, group=member["group"])
    ]
    config = _coverage_overlay(f"overlay:group:{overlay['name']}", name, ["Coverage"], sources, signed=signed)
    config["displays"][0]["height"] = max(200, 12 * len(sources) + 8)
    return config


def _check_config_track_ids(config: dict[str, Any]) -> None:
    try:
        ids = [assembly["sequence"]["trackId"] for assembly in config["assemblies"]]
        ids.extend(track["trackId"] for track in config["tracks"])
    except (KeyError, TypeError) as exc:
        raise ValidationError("config.json must define assembly and track IDs") from exc
    if any(not isinstance(track_id, str) for track_id in ids):
        raise ValidationError("config.json track IDs must be strings")
    if len(set(ids)) != len(ids):
        raise ValidationError("config.json has duplicate track IDs")


def make_config(contigs: dict[str, int], annotation_display: str | None,
                tracks: tuple[BundleTrack, ...],
                grouped_overlays: list[dict[str, Any]]) -> dict[str, Any]:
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
            "displays": [{
                "type": "LinearBasicDisplay", "displayId": f"{ANNOTATION_TRACK_ID}-LinearBasicDisplay",
                "renderer": {
                    "type": "CanvasFeatureRenderer",
                    "color1": ("jexl:get(feature,'strand')==1?'#DC2A2A':"
                               "get(feature,'strand')==-1?'#4141BA':'#8C8C8C'"),
                },
            }],
        })
    overlays = _overlay_ids(tracks)
    for form, track_id in overlays.items():
        signed = form.startswith("stranded")
        name = "Stranded coverage (all read groups)" if signed else "Coverage (all read groups)"
        if form.endswith("_scaled"):
            name += f" · {tracks[0].coverage.scaling_unit}"
        jbrowse_tracks.append(_coverage_overlay(
            track_id, name, ["Coverage"], [source for track in tracks for source in series(track, form)],
            signed=signed))
    tracks_by_id = {track.track_id: track for track in tracks}
    grouped = [_grouped_overlay(overlay, tracks_by_id) for overlay in grouped_overlays]
    jbrowse_tracks.extend(grouped)
    for track in tracks:
        category = ["Alignments", track.technology.title(), track.label]
        metadata = {"technology": track.technology, "layout": track.layout, "read1": track.read1,
                    "read2": track.read2, "readGroupId": track.track_id}
        jbrowse_tracks.append(_alignments_track(
            track.track_id,
            f"{track.name} · full" + ((SKIPPED_TOO_DENSE if track.skipped else TOO_DENSE) if track.over_ceiling else ""),
            category, metadata, track.full_files[0]))
        for level in track.built:
            jbrowse_tracks.append(_alignments_track(
                level.display_track_id, f"{track.name} · display ~{level.tag}/100 kb", category,
                {**metadata, "displayTarget": level.target, "samplingProbability": level.probability,
                 "samplingSeed": level.seed},
                level.files[0]))
        for form in track.coverage.forms:
            track_id = f"{track.track_id}:{COVERAGE_FORMS[form]}"
            signed = form.startswith("stranded")
            scaled = form.endswith("_scaled")
            name = f"{track.name} · " + ("stranded coverage" if signed else "coverage (all reads)")
            if scaled:
                name += f" · {track.coverage.scaling_unit}"
            sources = series(track, form)
            if signed:
                coverage_track = _coverage_overlay(track_id, name, category, sources, signed=True)
            else:
                coverage_track = {
                    "type": "QuantitativeTrack", "trackId": track_id, "name": name, "assemblyNames": [ASSEMBLY],
                    "category": category, "adapter": {"type": "BigWigAdapter", "bigWigLocation": sources[0]["bigWigLocation"]},
                }
            if scaled and track.coverage.scale_factor is not None:
                coverage_track["metadata"] = {"scaleFactor": track.coverage.scale_factor}
            jbrowse_tracks.append(coverage_track)
    first_contig, first_length = next(iter(contigs.items()))
    default = tracks[0].default_track_id
    open_overlays = [overlay["trackId"] for overlay in grouped] or [next(iter(overlays.values()))]
    visible = [REFERENCE_TRACK_ID, *([ANNOTATION_TRACK_ID] if annotated else []), *open_overlays,
               *([default] if default else [])]
    config = {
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
    _check_config_track_ids(config)
    return config


def _policy_record(targets: list[int], ceiling: int, seed: int, skip: bool) -> dict[str, Any]:
    return {"targets": targets, "ceiling": ceiling, "seed": seed, "skip_display_tracks": skip, "window_bp": WINDOW_BP,
            "window_step_bp": WINDOW_STEP_BP, "long_contig_window_bp": WINDOW_BP + WINDOW_STEP_BP,
            "count": DENSITY_COUNT, "method": SAMPLING_METHOD}


def _level_record(level: DisplayLevel) -> dict[str, Any]:
    record: dict[str, Any] = {"target": level.target, "tag": level.tag, "status": level.status}
    if level.status == "built":
        record.update(track_id=level.display_track_id, files=list(level.files), probability=level.probability,
                      records=level.records, densest_window=level.display.as_dict())
    return record


def _scaling_record(n: int) -> dict[str, Any]:
    return {"n": n, "factor": 1_000_000 / n if n else None, "unit": SCALING_UNIT, "method": SCALING_METHOD}


def _read_group_record(track: BundleTrack) -> dict[str, Any]:
    scaling = {}
    if track.coverage.scale_factor is not None:
        scaling = {"coverage_scaling": {"source": "supplied", "factor": track.coverage.scale_factor,
                                        "unit": SUPPLIED_UNIT, "method": SUPPLIED_METHOD}}
    elif track.n is not None:
        scaling = {"coverage_scaling": _scaling_record(track.n)}
    return {
        "label": track.label, "technology": track.technology, "layout": track.layout, "track_id": track.track_id,
        "input_display_names": [track.read1, *([track.read2] if track.read2 else [])],
        "preset": track.preset,
        "counts": {"mapped": track.mapped, "total": track.total},
        "files": list(track.files),
        "full": {"track_id": track.track_id, "densest_window": track.densest.as_dict(),
                 "over_ceiling": track.over_ceiling},
        "coverage": track.coverage.record(),
        **scaling,
        "display_levels": [_level_record(level) for level in track.levels],
        "default_track_id": track.default_track_id,
    }


def _shared_policy(tracks: tuple[BundleTrack, ...]) -> tuple[list[int], int, int, bool]:
    """(targets, ceiling, seed, skip) of a bundle: every track has the same, and levels are all skipped or none."""
    first = tracks[0].levels[0]
    targets = [level.target for level in tracks[0].levels]
    skip = first.status == "skipped"
    if not targets or len(set(targets)) != len(targets):
        raise ValidationError("Display targets must be nonempty and distinct")
    for track in tracks:
        if [level.target for level in track.levels] != targets or any(
                (level.ceiling, level.seed) != (first.ceiling, first.seed) for level in track.levels):
            raise ValidationError(f"Track {track.track_id} was sampled with a different display policy")
        if any((level.status == "skipped") != skip for level in track.levels):
            raise ValidationError(f"Track {track.track_id} mixes skipped and sampled display levels with the bundle's")
    return targets, first.ceiling, first.seed, skip


def _preset(technology: Any, illumina_aligner: Any) -> str:
    if technology == "nanopore":
        return NANOPORE_PRESET
    if technology != "illumina" or illumina_aligner not in ILLUMINA_PRESETS:
        raise ValidationError(f"No aligner preset for technology {technology!r} with aligner {illumina_aligner!r}")
    return ILLUMINA_PRESETS[illumina_aligner]


def _check_run(run: Any, tracks: tuple[BundleTrack, ...], policy: tuple[list[int], int, int, bool]) -> None:
    """The run record is what the presets and the display policy were made from, so it must agree with both:
    each preset is the one its technology gets from run.illumina_aligner, and run's display fields equal the
    policy the levels carry."""
    if not isinstance(run, dict) or run.get("illumina_aligner") not in ILLUMINA_PRESETS \
            or type(run.get("skip_display_tracks")) is not bool:
        raise ValidationError("Manifest run needs illumina_aligner and a boolean skip_display_tracks")
    for track in tracks:
        if track.preset != _preset(track.technology, run["illumina_aligner"]):
            raise ValidationError(f"Read group {track.track_id} has preset {track.preset!r}, which does not follow "
                                  f"from its technology and run.illumina_aligner {run['illumina_aligner']!r}")
    coverage_policy = _coverage_policy(run)
    for track in tracks:
        if track.coverage != _coverage_products(track.track_id, track.technology, track.layout,
                                                track.coverage.strand_method, track.coverage.scale_factor,
                                                coverage_policy):
            raise ValidationError(f"Read group {track.track_id} disagrees with the run coverage options")
    targets, ceiling, seed, skip = policy
    recorded = (run.get("display_targets"), run.get("display_ceiling"), run.get("display_seed"), run["skip_display_tracks"])
    if recorded != (targets, ceiling, seed, skip):
        raise ValidationError("Manifest run display fields disagree with display_policy")


def make_manifest(
    root: Path, *, sample_name: str, reference_id: str, reference_display: str, annotation_display: str | None,
    contigs: dict[str, int], tracks: tuple[BundleTrack, ...], tool_versions: dict[str, str], run: dict[str, Any],
    grouped_overlays: list[dict[str, Any]],
) -> dict[str, Any]:
    annotated = annotation_display is not None
    return {
        "schema": "quickalign-bundle",
        "schema_version": SCHEMA_VERSION,
        "application": {"name": "quickalign", "version": run.get("pipeline_version", "unknown"), "engine": "nextflow"},
        "sample_name": sample_name,
        "reference": {"id": reference_id, "display_name": reference_display, "files": list(REFERENCE_FILES),
                      "contigs": [{"name": name, "length": length} for name, length in contigs.items()]},
        "annotation": {"display_name": annotation_display, "track_id": ANNOTATION_TRACK_ID,
                       "files": list(ANNOTATION_FILES)} if annotated else None,
        "display_policy": _policy_record(*_shared_policy(tracks)),
        "coverage_overlay_track_ids": _overlay_ids(tracks),
        "grouped_overlays": grouped_overlays,
        "read_groups": [_read_group_record(track) for track in tracks],
        "warnings": [],
        "tool_versions": dict(sorted(tool_versions.items())),
        "run": dict(sorted(run.items())),
        "jbrowse": {
            "cli_version": tool_versions.get("jbrowse", "not used"),
            "compatibility": "JBrowse 2 Desktop 4.3.0",
            "annotation_track_id": ANNOTATION_TRACK_ID if annotated else None,
            "text_index_attributes": TEXT_ATTRIBUTES.split(",") if annotated else [],
        },
        "files": [_file_record(root, path) for path in _iter_inventory_files(root)],
    }


README_OPENING = """quickalign JBrowse Desktop bundle: {sample}

Opening the bundle
1. Keep this entire directory together.
2. On Linux/macOS, run bash resolve-local.sh from a terminal (Bash required; no Python needed).
3. On Windows, double-click resolve-local.cmd (prefers PowerShell 7/pwsh, falls back to Windows PowerShell),
   or run resolve-local.ps1 in PowerShell.
4. Open the generated {sample}.local.jbrowse file in JBrowse Desktop 4.3.0.
   If the folder was renamed, the generated filename uses its current name.

"""

README_SAMPLED = """The initial view shows the reference{annotation}, {coverage_view} and the first read group's default
alignment track at the first contig (up to 100,000 bases). Every other track is in the track selector.

The tracks
{track_notes}
- "<label> (<layout>) · display ~N/100 kb": a sampled copy of the alignments with about N records in the densest
  100 kb window, never more than --display_ceiling, so JBrowse can draw it. A sampled read's mate and other
  alignments are always kept. manifest.json records the sampling probability and seed.
- "<label> (<layout>) · full": every alignment (alignments/<track>.bam). When its name says dense regions will
  not render, JBrowse cannot draw it in those regions at any zoom; use the display and coverage tracks there.
  The full BAM stays complete for downloads and command-line tools.
- "Max layout height reached" on a deep alignment track is normal: JBrowse draws the rows that fit.
"""

README_SKIPPED = """Sampled display tracks were disabled for this run (--skip_display_tracks). The initial view shows the
reference{annotation} and {coverage_view} at the first contig (up to 100,000 bases), {first}.
Every other track is in the track selector.

The tracks
{track_notes}
- "<label> (<layout>) · full": every alignment (alignments/<track>.bam). When its name says dense regions will
  not render, JBrowse cannot draw it in those regions at any zoom; use the coverage tracks there, or run again
  without --skip_display_tracks to get sampled display tracks. The full BAM stays complete for downloads and
  command-line tools.
- "Max layout height reached" on a deep alignment track is normal: JBrowse draws the rows that fit.
"""

README_CLOSING = """
config.json stays portable and unchanged; local.template.jbrowse uses a bundle-root token.
The generated local file contains paths for the bundle's current location. Run the resolver
again after moving the directory. Browser-downloaded archives may be blocked by Windows
Mark-of-the-Web; unblock the archive or scripts in Windows Properties if necessary.
"""


def _coverage_readme(tracks: tuple[BundleTrack, ...], grouped_overlays: list[dict[str, Any]]) -> str:
    overlays = _overlay_ids(tracks)
    if grouped_overlays:
        tracks_by_id = {track.track_id: track for track in tracks}
        lines = ["- The initial view opens these groups overlays."]
        lines.extend(f"  - {_grouped_overlay(overlay, tracks_by_id)['name']}" for overlay in grouped_overlays)
        lines.extend([
            "- All-samples overlays are available in the track selector.",
            "- Each group has one hue and each member one shade. After eight hues or four shades, colours repeat. "
            "The legend names every line.",
        ])
    else:
        default = next(iter(overlays))
        unit = "scaled" if default.endswith("_scaled") else "raw"
        layout = "stranded" if default.startswith("stranded") else "unstranded"
        lines = [f"- The initial view opens the {unit} {layout} overlay for all read groups."]
    lines.append(f"- {COVERAGE_SEMANTICS}")
    if any("unstranded" in track.coverage.forms for track in tracks):
        lines.append('- Unstranded coverage for one group is in coverage/<track>.bw. For raw depth, the track menu\n'
                     '  offers Score > Scale type > Log scale.')
    if "stranded" in overlays:
        lines.append('- "Stranded coverage (all read groups)" shows both signs for each Illumina group.\n'
                     '  The plus and minus BigWigs are in coverage/plus/ and coverage/minus/.')
    if "unstranded" in overlays or "stranded" in overlays:
        lines.append(f"- Raw precision. {BIGWIG_PRECISION}")
    if "stranded" in overlays or "stranded_scaled" in overlays:
        lines.extend([
            '- Keep signed tracks linear to see plus (+) and minus (−) Illumina depth. Each Nanopore group\n'
            '  has one unstranded line (±) in the same units as the rest of its overlay.',
            f'- This bundle uses a {tracks[0].coverage.strandedness} library direction. The method and flag masks\n'
            '  are in each stranded coverage record in manifest.json.',
            f'- {STRANDED_DEPTH_EQUALITY if "stranded" in overlays else STRAND_INTEGER_EQUALITY}',
        ])
    if "unstranded_scaled" in overlays or "stranded_scaled" in overlays:
        coverage = tracks[0].coverage
        lines.append(f'- Scaled titles include "{coverage.scaling_unit}". The BigWigs use coverage/scaled/<track>.bw\n'
                     '  for unstranded depth and coverage/scaled/{plus,minus}/<track>.bw for signed depth.')
        if coverage.scale_factor is not None:
            lines.extend([
                f"- {SUPPLIED_METHOD}",
                "- The coverage_scaling record in manifest.json gives each read group's supplied factor.",
                f"- Scaled precision. {SUPPLIED_PRECISION}",
            ])
        else:
            lines.extend([
                f"- {SCALING_METHOD}",
                '- The coverage_scaling record in manifest.json gives N and factor 1000000 / N, with a null factor at zero.',
                f"- Scaled precision. {SCALED_PRECISION}",
            ])
    return "\n".join(lines)


def write_readmes(root: Path, sample: str, *, annotated: bool, tracks: tuple[BundleTrack, ...],
                  grouped_overlays: list[dict[str, Any]]) -> None:
    annotation = ", the annotation" if annotated else ""
    coverage_view = "the groups overlays" if grouped_overlays else "the coverage overlay"
    track_notes = _coverage_readme(tracks, grouped_overlays)
    if annotated:
        track_notes = ("- The annotation track shows plus-strand features in red, minus-strand features in blue "
                       "and unstranded features in grey.\n" + track_notes)
    if tracks[0].skipped:
        first = ("with the first read group's full alignments" if tracks[0].default_track_id
                 else "without an alignment track: the first read group's full alignments are too dense to open by default")
        body = README_SKIPPED.format(annotation=annotation, first=first, track_notes=track_notes,
                                     coverage_view=coverage_view)
    else:
        body = README_SAMPLED.format(annotation=annotation, track_notes=track_notes, coverage_view=coverage_view)
    text = README_OPENING.format(sample=sample) + body + README_CLOSING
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
    coverage_policy = _coverage_policy(manifest.get("run"))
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
            coverage_record = group["coverage"]
            signed = coverage_record.get("stranded", coverage_record.get("stranded_scaled"))
            method = signed["strand_method"] if signed is not None else ""
            n = factor = None
            scaling = group.get("coverage_scaling")
            if isinstance(scaling, dict) and "source" in scaling:
                factor = scaling.get("factor")
                if scaling["source"] != "supplied" or "n" in scaling or factor is None:
                    raise ValidationError(f"Read group {group['track_id']} has invalid supplied coverage_scaling")
            elif coverage_policy[2] != "off":
                n = scaling.get("n") if isinstance(scaling, dict) else None
                if type(n) is not int or n < 0:
                    raise ValidationError(f"Read group {group['track_id']} requires a nonnegative integer coverage_scaling.n")
            coverage = _coverage_products(group["track_id"], group["technology"], group["layout"], method,
                                          factor, coverage_policy)
            tracks.append(BundleTrack(group["track_id"], group["label"], group["technology"], group["layout"],
                                      names[0], names[1] if len(names) > 1 else None, tuple(levels),
                                      group["preset"], coverage, group["counts"]["mapped"], group["counts"]["total"], n))
    except (KeyError, TypeError, IndexError, AttributeError) as exc:
        raise ValidationError(f"Manifest read groups are malformed: {exc!r}") from exc
    if not tracks or len({track.track_id for track in tracks}) != len(tracks) or any(not track.levels for track in tracks):
        raise ValidationError("Manifest needs read groups with unique track IDs and display levels")
    _check_scale_factors(track.coverage.scale_factor for track in tracks)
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


def coverage_paths(root: Path) -> set[str]:
    return {path.relative_to(root).as_posix() for path in (root / "coverage").rglob("*")
            if path.is_symlink() or not path.is_dir()}


def _check_grouped_overlays(overlays: Any, track_ids: set[str]) -> None:
    if not isinstance(overlays, list):
        raise ValidationError("grouped_overlays must be a list")
    names: set[str] = set()
    for overlay in overlays:
        if not isinstance(overlay, dict) or set(overlay) != {"name", "members"}:
            raise ValidationError("grouped_overlays entries must have name and members")
        name, members = overlay["name"], overlay["members"]
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValidationError("grouped_overlays names must be nonempty and unique")
        names.add(name)
        if not isinstance(members, list) or not members:
            raise ValidationError(f"grouped_overlays {name!r} needs a nonempty members list")
        seen: set[str] = set()
        for member in members:
            if not isinstance(member, dict) or set(member) != {"track_id", "group", "color"}:
                raise ValidationError(f"grouped_overlays {name!r} members must have track_id, group and color")
            track_id, group, color = member["track_id"], member["group"], member["color"]
            if not isinstance(track_id, str) or track_id not in track_ids or track_id in seen:
                raise ValidationError(f"grouped_overlays {name!r} has an unknown or repeated track_id: {track_id!r}")
            seen.add(track_id)
            if not isinstance(group, str) or not group.strip():
                raise ValidationError(f"grouped_overlays {name!r} member {track_id!r} needs a nonempty group")
            if not isinstance(color, str) or not re.fullmatch(r"#[0-9a-f]{6}", color):
                raise ValidationError(f"grouped_overlays {name!r} member {track_id!r} has an invalid color")


def validate_bundle(path: Path) -> dict[str, Any]:
    """Check a finished bundle: inventory safety and sizes, the schema-5 manifest, and that config.json and
    local.template.jbrowse are exactly what the manifest implies. Hashes record creation provenance.
    The coverage directory must contain exactly the selected files. Display files are forbidden when levels
    were skipped. Untracked additions elsewhere are tolerated."""
    root = Path(path)
    if not root.is_dir() or root.is_symlink():
        raise ValidationError("Bundle path must be a non-symlink directory")
    try:
        root = root.resolve(strict=True)
    except OSError as exc:
        raise ValidationError(f"Could not resolve bundle path: {exc}") from exc
    manifest = _read_json(_contained_regular_file(root, PurePosixPath("manifest.json"), context="manifest"),
                          label="manifest.json", maximum=MAX_MANIFEST_BYTES)
    if not isinstance(manifest, dict) or manifest.get("schema") != "quickalign-bundle" \
            or manifest.get("schema_version") != SCHEMA_VERSION:
        raise ValidationError("Unsupported quickalign bundle manifest (expected schema_version 5)")
    seen = _inventory(root, manifest.get("files"))
    annotation = manifest.get("annotation")
    annotated = annotation is not None
    required = set(BASE_FILES) | (set(ANNOTATION_FILES) | set(TRIX_FILES) if annotated else set())
    if not required <= seen:
        raise ValidationError(f"Required assets missing from manifest: {sorted(required - seen)}")
    if not annotated and any(name.startswith(("annotation/", "trix/")) for name in seen):
        raise ValidationError("Unannotated bundles must not contain annotation or Trix files")
    try:
        reference = manifest["reference"]
        if not isinstance(reference["id"], str) or not SAFE_TOKEN.fullmatch(reference["id"]):
            raise ValidationError("Manifest reference.id must be a safe identifier")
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
    grouped_overlays = manifest.get("grouped_overlays")
    _check_grouped_overlays(grouped_overlays, {track.track_id for track in tracks})
    for group, track in zip(manifest["read_groups"], tracks, strict=True):
        if not set(track.files) <= seen:
            raise ValidationError(f"Track files missing from manifest: {track.track_id}")
        if track.n is not None:
            path = _contained_regular_file(root, PurePosixPath(track.full_files[2]), context="coverage_scaling")
            try:
                report = path.read_text(encoding="utf-8")
            except (OSError, UnicodeError) as exc:
                raise ValidationError(f"Read group {track.track_id}: cannot read flagstat {path}: {exc}") from exc
            n = qualifying_reads(report, track.track_id)
            scaling = group["coverage_scaling"]
            if type(scaling.get("factor")) is bool or scaling != _scaling_record(n):
                raise ValidationError(f"Read group {track.track_id} has inconsistent coverage_scaling")
        if group != _read_group_record(track):
            raise ValidationError(f"Manifest read group {track.track_id} is inconsistent")
    policy = _shared_policy(tracks)
    if manifest.get("display_policy") != _policy_record(*policy):
        raise ValidationError("Manifest display_policy is inconsistent with its read groups")
    _check_run(manifest.get("run"), tracks, policy)
    display_dir = root / "alignments" / "display"
    if policy[3] and (any(name.startswith("alignments/display/") for name in seen)
                      or (display_dir.is_dir() and any(display_dir.iterdir()))):
        raise ValidationError("A bundle with skipped display levels must not contain display files")
    coverage = {name for track in tracks for name in track.coverage.files}
    if coverage != coverage_paths(root) or coverage != {name for name in seen if name.startswith("coverage/")}:
        raise ValidationError("Coverage product files and inventory do not match the selected coverage")
    if manifest.get("coverage_overlay_track_ids") != _overlay_ids(tracks):
        raise ValidationError("Manifest coverage_overlay_track_ids are wrong")

    config = _read_json(root / "config.json", label="config.json", maximum=MAX_CONFIG_BYTES)
    if not isinstance(config, dict):
        raise ValidationError("config.json must contain an object")
    _check_config_track_ids(config)
    portable = dict(config)
    search = portable.pop("aggregateTextSearchAdapters", None)
    if portable != make_config(contigs, annotation_display, tracks, grouped_overlays):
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
    """Shared by both bundle CLIs: safe prefix and IDs, unique IDs, tracks in samplesheet order, an aligner and
    a complete display policy."""
    if not isinstance(inputs["prefix"], str) or not SAFE_TOKEN.fullmatch(inputs["prefix"]):
        raise ValidationError(f"Unsafe bundle prefix: {inputs['prefix']!r}")
    reference = inputs.get("reference")
    if not isinstance(reference, dict) or not isinstance(reference.get("id"), str) \
            or not SAFE_TOKEN.fullmatch(reference["id"]):
        raise ValidationError("Bundle inputs need a safe reference.id")
    ids = [item["track_id"] for item in inputs["tracks"]]
    orders = [item["order"] for item in inputs["tracks"]]
    if not ids or len(set(ids)) != len(ids):
        raise ValidationError("A bundle needs at least one track and unique track IDs")
    if any(not isinstance(track_id, str) or not SAFE_TOKEN.fullmatch(track_id) for track_id in ids):
        raise ValidationError(f"Unsafe track ID in bundle inputs: {ids!r}")
    reserved = RESERVED_TRACK_IDS.intersection(ids)
    if reserved:
        raise ValidationError(f"Bundle inputs contain reserved track IDs in bundle inputs: {sorted(reserved)}")
    _check_grouped_overlays(inputs.get("grouped_overlays"), set(ids))
    if orders != sorted(set(orders)):
        raise ValidationError("Tracks must arrive sorted by samplesheet order")
    run = inputs["run"]
    if run.get("illumina_aligner") not in ILLUMINA_PRESETS:
        raise ValidationError(f"Bundle inputs need run.illumina_aligner, one of {sorted(ILLUMINA_PRESETS)}")
    coverage_policy = _coverage_policy(run)
    _check_scale_factors(item.get("scale_factor") for item in inputs["tracks"])
    for item in inputs["tracks"]:
        _coverage_products(item["track_id"], item["technology"], item["layout"], item.get("strand_method"),
                           item.get("scale_factor"), coverage_policy)
    targets = run.get("display_targets")
    if not isinstance(targets, list) or not targets or len(set(targets)) != len(targets) or any(
            type(target) is not int or target < 1 for target in targets):
        raise ValidationError("Bundle inputs need distinct positive integer run.display_targets")
    if type(run.get("display_ceiling")) is not int or run["display_ceiling"] <= max(targets):
        raise ValidationError("Bundle inputs need an integer run.display_ceiling above every display target")
    if type(run.get("display_seed")) is not int or run["display_seed"] < 0:
        raise ValidationError("Bundle inputs need a non-negative integer run.display_seed")
    if type(run.get("skip_display_tracks")) is not bool:
        raise ValidationError("Bundle inputs need a boolean run.skip_display_tracks")


def tracks_from_inputs(inputs: dict, levels: dict[str, tuple[DisplayLevel, ...]]) -> tuple[BundleTrack, ...]:
    aligner = inputs["run"]["illumina_aligner"]
    coverage_policy = _coverage_policy(inputs["run"])
    return tuple(
        BundleTrack(item["track_id"], item["label"], item["technology"], item["layout"], item["read_names"][0],
                    item["read_names"][1] if len(item["read_names"]) > 1 else None, levels[item["track_id"]],
                    _preset(item["technology"], aligner),
                    _coverage_products(item["track_id"], item["technology"], item["layout"], item.get("strand_method"),
                                       item.get("scale_factor"), coverage_policy))
        for item in inputs["tracks"]
    )


def config_from_inputs(inputs: dict, contigs: dict[str, int], levels: dict[str, tuple[DisplayLevel, ...]]) -> dict[str, Any]:
    """The portable config (without text search) implied by one bundle's inputs and display levels."""
    annotation = inputs["annotation"]
    return make_config(contigs, annotation["display_name"] if annotation else None, tracks_from_inputs(inputs, levels),
                       inputs["grouped_overlays"])
