#!/usr/bin/env python3
"""Full-reference, full-depth composition under the pinned samtools pileup policy.

Ordinary observations are scanned/countable bytes, never Python objects per read.
The exact count table is authoritative; bedGraphs/BigWigs are browser summaries.
"""
from __future__ import annotations

import argparse
import base64
from contextlib import ExitStack
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
import time
import zlib

from qa_common import SAFE_TOKEN, ValidationError, run_cli

SAMTOOLS_IMAGE = 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'
HTSLIB_IMAGE = 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'
UCSC_IMAGE = 'quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a'
UTILS_IMAGE = 'localhost/quickalign-utils:0.1.0'
POLICY = dict(min_mapping_quality=20, min_base_quality=20, exclude_flags=1796,
              max_depth_argument=0, baq=False, count_orphans=True, reverse_del=True,
              overlap_policy='htslib_1.22.1_proper_pair_adjustment',
              positions='all_reference_positions', fraction_denominator='acgt_depth')
COLUMNS = ['contig', 'pos', 'ref', 'pileup_depth', 'acgt_depth'] + [
    f'{base}_{strand}' for base in ('A', 'C', 'G', 'T', 'N', 'DEL', 'SKIP')
    for strand in ('fwd', 'rev')]
BASES = b'ACMGRSVTWYHKDBNacmgrsvtwyhkdbn'
OBSERVATIONS = BASES + b'.,*#><'
INVALID_OBSERVATION = re.compile(rb'[^' + re.escape(OBSERVATIONS) + rb']')
EXCEPTION = re.compile(rb'[\^$+\-]')
DIGITS = re.compile(rb'[0-9]+')
INVALID_QUALITY = re.compile(rb'[^!-~]')
INVALID_REFERENCE = re.compile(rb'[^ACMGRSVTWYHKDBN]')
# htslib's insertion writer uses seq_nt16_str, including BAM code 0 ('=').
INSERTION = re.compile(rb'[=ACMGRSVTWYHKDBNacmgrsvtwyhkdbn*#]+')
DELETION = re.compile(rb'[ACMGRSVTWYHKDBNacmgrsvtwyhkdbn]+')
STAGES = ['SAMTOOLS_COMPOSITION_PILEUP', 'COMPOSITION_SUMMARY',
          'HTSLIB_COMPOSITION_COUNTS', 'UCSC_COMPOSITION_BIGWIG', 'COMPOSITION_PRODUCTS']


def validate_policy(policy: dict) -> dict:
    if type(policy) is not dict or set(policy) != set(POLICY):
        raise ValidationError('Composition policy has missing or unknown keys')
    for key, default in POLICY.items():
        value = policy[key]
        if type(value) is not type(default):
            raise ValidationError(f'Composition policy {key} has an invalid type')
        if key == 'min_mapping_quality':
            valid = 0 <= value <= 255
        elif key == 'min_base_quality':
            valid = 1 <= value <= 93
        else:
            valid = value == default
        if not valid:
            raise ValidationError(f'Composition policy {key} is invalid')
    return policy


def decode_policy(encoded: str) -> dict:
    try:
        return validate_policy(json.loads(base64.b64decode(encoded, validate=True)))
    except (ValueError, UnicodeError, TypeError) as exc:
        raise ValidationError('Invalid encoded composition policy') from exc


def observation_counts(bases: bytes, qualities: bytes, depth: int, ref: bytes, min_bq: int = 1) -> list[int]:
    """Remove exceptional markup in linear scans, then count fixed byte alphabets.

    The writer permits insertion followed by deletion on one observation. Start/end
    and indel placement are checked as well as suffix length and alphabet. Positions
    within an indel suffix or the byte following ^ are never scanned as markup.
    """
    if depth == 0:
        if bases != b'*' or qualities != b'*':
            raise ValidationError('Zero-depth pileup requires * * placeholders')
        return [0] * 14
    if depth < 0 or not bases or not qualities:
        raise ValidationError('Pileup has empty fields or invalid depth')
    runs = []
    cursor = 0
    # State is only needed around exceptional tokens, not per ordinary observation.
    previous = None
    while match := EXCEPTION.search(bases, cursor):
        index, token = match.start(), match.group()
        run = bases[cursor:index]
        if run:
            runs.append(run)
            previous = 'observation'
        if token == b'^':
            if index + 2 >= len(bases) or not 33 <= bases[index + 1] <= 126 or bases[index + 2] not in OBSERVATIONS:
                raise ValidationError('Malformed pileup read-start marker')
            cursor, previous = index + 2, 'start'
        elif token == b'$':
            if previous not in ('observation', 'insertion', 'deletion'):
                raise ValidationError('Misplaced pileup read-end marker')
            cursor, previous = index + 1, 'end'
        else:
            if previous != 'observation' and not (token == b'-' and previous == 'insertion'):
                raise ValidationError('Misplaced pileup indel suffix')
            digits = DIGITS.match(bases, index + 1)
            if digits is None or digits.group().startswith(b'0'):
                raise ValidationError('Invalid pileup indel length')
            # Bound against the line before integer conversion (also defeats huge digit strings).
            if len(digits.group()) > len(str(len(bases))):
                raise ValidationError('Truncated pileup indel suffix')
            length = int(digits.group())
            start, end = digits.end(), digits.end() + length
            alphabet = INSERTION if token == b'+' else DELETION
            if end > len(bases) or alphabet.fullmatch(bases, start, end) is None:
                raise ValidationError('Truncated or invalid pileup indel suffix')
            cursor, previous = end, 'insertion' if token == b'+' else 'deletion'
    if cursor < len(bases):
        runs.append(bases[cursor:])
    observations = b''.join(runs)
    if INVALID_OBSERVATION.search(observations):
        raise ValidationError('Invalid pileup observation alphabet')
    if len(observations) != depth or len(qualities) != depth:
        raise ValidationError('Pileup depth/observation/quality cardinalities differ')
    if INVALID_QUALITY.search(qualities) or min(qualities) < 33 + min_bq:
        raise ValidationError('Pileup qualities violate declared base-quality policy')
    counts = []
    for base in b'ACGT':
        counts.extend((observations.count(base), observations.count(base + 32)))
    n_forward = sum(observations.count(base) for base in b'MRSVWYHKDBN')
    n_reverse = sum(observations.count(base) for base in b'mrsvwyhkdbn')
    if ref in (b'A', b'C', b'G', b'T'):
        index = b'ACGT'.index(ref) * 2
        counts[index] += observations.count(b'.')
        counts[index + 1] += observations.count(b',')
    else:
        n_forward += observations.count(b'.')
        n_reverse += observations.count(b',')
    counts.extend((n_forward, n_reverse, observations.count(b'*'), observations.count(b'#'),
                   observations.count(b'>'), observations.count(b'<')))
    if sum(counts) != depth:
        raise ValidationError('Impossible pileup counts')
    return counts


class Reference:
    """FAI-backed 64 KiB base cache; does not retain a chromosome/genome."""
    def __init__(self, fasta: Path, fai: Path):
        self.contigs = []
        seen = set()
        with fai.open('rb') as handle:
            for line in handle:
                fields = line.rstrip(b'\n').split(b'\t')
                if len(fields) != 5 or not fields[0] or any(DIGITS.fullmatch(x) is None for x in fields[1:]):
                    raise ValidationError('Invalid reference FAI')
                name = fields[0]
                length, offset, line_bases, line_bytes = map(int, fields[1:])
                if name in seen or length < 1 or line_bases < 1 or line_bytes < line_bases or any(x <= 32 for x in name):
                    raise ValidationError('Invalid reference FAI contig')
                seen.add(name)
                self.contigs.append((name, length, offset, line_bases, line_bytes))
        if not self.contigs:
            raise ValidationError('Empty reference FAI')
        self.handle = fasta.open('rb')
        self.cache = b''
        self.cache_key = None

    def close(self):
        self.handle.close()

    def base(self, contig: int, pos: int) -> bytes:
        name, length, offset, width, physical = self.contigs[contig]
        start = (pos - 1) // 65536 * 65536
        key = contig, start
        if key != self.cache_key:
            end = min(start + 65536, length) - 1
            first = offset + start // width * physical + start % width
            last = offset + end // width * physical + end % width
            self.handle.seek(first)
            self.cache = self.handle.read(last - first + 1).replace(b'\n', b'').replace(b'\r', b'').upper()
            if len(self.cache) != end - start + 1 or INVALID_REFERENCE.search(self.cache):
                raise ValidationError(f'Invalid reference FASTA/FAI for {name!r}')
            self.cache_key = key
        return self.cache[pos - 1 - start:pos - start]


class BedGraph:
    def __init__(self, handle):
        self.handle = handle
        self.pending = None

    def flush(self):
        if self.pending:
            contig, start, end, value = self.pending
            self.handle.write(f'{contig}\t{start}\t{end}\t{value}\n')
            self.pending = None

    def add(self, contig: str, pos: int, value: str | None):
        if value is None:
            self.flush()
        elif self.pending and self.pending[0] == contig and self.pending[2] == pos - 1 and self.pending[3] == value:
            self.pending[2] = pos
        else:
            self.flush()
            self.pending = [contig, pos - 1, pos, value]


def dump_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def summarize(pileup: Path, fasta: Path, fai: Path, policy: dict, out: Path) -> dict:
    validate_policy(policy)
    started = time.monotonic()
    out.mkdir(parents=True, exist_ok=True)
    counts = dict(reference_positions=0, acgt_positions=0, pileup_observations=0, acgt_observations=0)
    metrics = dict(uncompressed_pileup_bytes=0, compressed_pileup_bytes=pileup.stat().st_size,
                   maximum_line_bytes=0)
    reference = Reference(fasta, fai)
    try:
        with ExitStack() as stack:
            stack.callback(reference.close)
            source = stack.enter_context(gzip.open(pileup, 'rb'))
            table = stack.enter_context((out / 'counts.tsv').open('wt', encoding='utf-8', newline='\n'))
            table.write('#' + '\t'.join(COLUMNS) + '\n')
            graphs = {base: BedGraph(stack.enter_context((out / f'{base}.bedgraph').open('wt', encoding='utf-8')))
                      for base in ('depth', 'A', 'C', 'G', 'T')}
            for contig_index, (name, length, *_fai) in enumerate(reference.contigs):
                for pos in range(1, length + 1):
                    line = source.readline()
                    metrics['uncompressed_pileup_bytes'] += len(line)
                    metrics['maximum_line_bytes'] = max(metrics['maximum_line_bytes'], len(line))
                    if not line.endswith(b'\n'):
                        raise ValidationError(f'Missing/truncated pileup position {name!r}:{pos}')
                    fields = line[:-1].split(b'\t')
                    if len(fields) != 6 or any(not field for field in fields):
                        raise ValidationError('Pileup requires six nonempty fields')
                    chrom, position, ref, declared, bases, qualities = fields
                    if chrom != name or position != str(pos).encode():
                        raise ValidationError(f'Unexpected pileup position; expected {name!r}:{pos}')
                    if len(ref) != 1 or ref.upper() != reference.base(contig_index, pos):
                        raise ValidationError('Pileup reference differs from prepared FASTA')
                    if DIGITS.fullmatch(declared) is None or len(declared) > 10:
                        raise ValidationError('Invalid pileup depth')
                    depth = int(declared)
                    if depth > 2147483647:
                        raise ValidationError('Pileup depth exceeds tool integer capacity')
                    values = observation_counts(bases, qualities, depth, ref.upper(), policy['min_base_quality'])
                    acgt = sum(values[:8])
                    chrom_text, ref_text = chrom.decode('utf-8'), ref.upper().decode('ascii')
                    table.write('\t'.join(map(str, [chrom_text, pos, ref_text, depth, acgt, *values])) + '\n')
                    graphs['depth'].add(chrom_text, pos, str(acgt))
                    for index, base in enumerate('ACGT'):
                        value = format((values[2 * index] + values[2 * index + 1]) / acgt, '.12g') if acgt else None
                        graphs[base].add(chrom_text, pos, value)
                    counts['reference_positions'] += 1
                    counts['acgt_positions'] += int(acgt > 0)
                    counts['pileup_observations'] += depth
                    counts['acgt_observations'] += acgt
            if source.read(1):
                raise ValidationError('Extra pileup positions/contigs')
            for graph in graphs.values():
                graph.flush()
    except (OSError, EOFError, UnicodeError, zlib.error) as exc:
        raise ValidationError(f'Could not read composition input: {exc}') from exc
    metrics['converter_elapsed_seconds'] = time.monotonic() - started
    metrics['uncompressed_bytes_per_second'] = metrics['uncompressed_pileup_bytes'] / metrics['converter_elapsed_seconds']
    summary = dict(counts=counts, fraction_status='available' if counts['acgt_observations'] else 'no_usable_bases', metrics=metrics)
    dump_json(out / 'summary.json', summary)
    (out / 'fraction_status.txt').write_text(summary['fraction_status'] + '\n')
    return summary


def hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def package(staged: Path, summary_path: Path, policy: dict, identity: dict, provenance: list[Path], out: Path):
    validate_policy(policy)
    if type(identity) is not dict or set(identity) != {'reference_id', 'track_id', 'technology', 'layout'}:
        raise ValidationError('Invalid composition identity keys')
    for key in ('reference_id', 'track_id'):
        if type(identity[key]) is not str or SAFE_TOKEN.fullmatch(identity[key]) is None:
            raise ValidationError('Unsafe composition identity')
    if identity['technology'] not in ('illumina', 'nanopore') or identity['layout'] not in ('single', 'paired', 'interleaved'):
        raise ValidationError('Invalid composition technology/layout')
    if identity['technology'] == 'nanopore' and identity['layout'] != 'single':
        raise ValidationError('Invalid nanopore composition layout')
    summary = json.loads(summary_path.read_text())
    status = summary['fraction_status']
    if status not in ('available', 'no_usable_bases'):
        raise ValidationError('Invalid composition fraction status')
    expected = {'counts.tsv.gz', 'counts.tsv.gz.tbi', 'depth.bw'}
    if status == 'available':
        expected |= {f'{base}.bw' for base in 'ACGT'}
    if {p.name for p in staged.iterdir()} != expected:
        raise ValidationError('Composition product file set differs from fraction status')
    totals = summary['counts']
    if set(totals) != {'reference_positions', 'acgt_positions', 'pileup_observations', 'acgt_observations'} or any(type(v) is not int or v < 0 for v in totals.values()):
        raise ValidationError('Invalid composition summary counts')
    if not 0 <= totals['acgt_positions'] <= totals['reference_positions'] or not 0 <= totals['acgt_observations'] <= totals['pileup_observations'] or (status == 'available') != (totals['acgt_observations'] > 0) or (totals['acgt_positions'] > 0) != (totals['acgt_observations'] > 0):
        raise ValidationError('Inconsistent composition summary counts')
    records = [json.loads(p.read_text()) for p in provenance]
    if any(type(r) is not dict or set(r) != {'stage', 'commands', 'tools'} or r['stage'] not in STAGES for r in records):
        raise ValidationError('Invalid composition provenance fields/stage')
    records.sort(key=lambda r: STAGES.index(r['stage']))
    if [r['stage'] for r in records] != STAGES:
        raise ValidationError('Missing/duplicate composition command provenance')
    commands, tools = [], {}
    pins = {'samtools': ('1.22.1', SAMTOOLS_IMAGE), 'bgzip': ('1.22.1', HTSLIB_IMAGE),
            'tabix': ('1.22.1', HTSLIB_IMAGE), 'ucsc-bedgraphtobigwig': ('482', UCSC_IMAGE),
            'python': (None, UTILS_IMAGE), 'gzip': (None, SAMTOOLS_IMAGE)}
    for record in records:
        if type(record['commands']) is not list or not record['commands'] or type(record['tools']) is not list:
            raise ValidationError('Invalid composition provenance command/tool lists')
        if record['stage'] == 'SAMTOOLS_COMPOSITION_PILEUP':
            canonical = [['samtools', 'mpileup', '-aa', '-A', '-B', '-d', '0',
                          '-q', str(policy['min_mapping_quality']), '-Q', str(policy['min_base_quality']),
                          '--ff', '1796', '--reverse-del', '-f', 'input/assembly.fasta', 'input/reads.bam'],
                         ['gzip', '-1n']]
            if record['commands'] != canonical:
                raise ValidationError('Pileup command provenance contradicts composition policy')
        for argv in record['commands']:
            if type(argv) is not list or not argv or any(type(a) is not str or not a or '\x00' in a or a.startswith('/') for a in argv):
                raise ValidationError('Command provenance requires relative literal argv')
            commands.append(dict(stage=record['stage'], argv=argv))
        for tool in record['tools']:
            if type(tool) is not dict or set(tool) != {'name', 'version', 'image'} or type(tool['name']) is not str or tool['name'] not in pins:
                raise ValidationError('Invalid composition tool provenance')
            version, image = pins[tool['name']]
            if tool['image'] != image or type(tool['version']) is not str or not tool['version'] or (version is not None and tool['version'] != version):
                raise ValidationError('Composition tool pin/version mismatch')
            key = tool['name'], tool['image']
            if key in tools and tools[key] != tool:
                raise ValidationError('Conflicting composition tool versions')
            tools[key] = tool
    if {name for name, _ in tools} != set(pins):
        raise ValidationError('Missing composition tool versions')
    if out.exists():
        raise ValidationError('Composition output directory already exists')
    out.mkdir(parents=True)
    files = []
    for name in sorted(expected):
        source = staged / name
        # Nextflow stages symlinks. Resolve known staged files, copy regular bytes; never copy a link.
        if not source.is_file() or source.stat().st_size == 0:
            raise ValidationError(f'Invalid/empty composition product {name}')
        destination = out / name
        shutil.copyfile(source, destination)
        files.append(dict(path=name, size=destination.stat().st_size, sha256=hash_file(destination)))
    metadata = dict(schema='quickalign-mixed-product', schema_version=1, kind='composition',
                    **identity, source='canonical_full_bam', policy=policy,
                    tools=sorted(tools.values(), key=lambda t: (t['name'], t['image'])),
                    commands=commands, counts=totals, status='complete', fraction_status=status, files=files)
    dump_json(out / 'analysis.json', metadata)
    return metadata


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    summarize_parser = sub.add_parser('summary')
    for name in ('pileup', 'fasta', 'fai', 'out'):
        summarize_parser.add_argument('--' + name, type=Path, required=True)
    summarize_parser.add_argument('--policy-b64', required=True)
    packaging = sub.add_parser('products')
    for name in ('staged', 'summary', 'out'):
        packaging.add_argument('--' + name, type=Path, required=True)
    packaging.add_argument('--policy-b64', required=True)
    packaging.add_argument('--identity-b64', required=True)
    packaging.add_argument('--provenance', type=Path, nargs='+', required=True)
    args = parser.parse_args(argv)
    try:
        policy = decode_policy(args.policy_b64)
        if args.command == 'summary':
            result = summarize(args.pileup, args.fasta, args.fai, policy, args.out)
            print(json.dumps(result['metrics'], sort_keys=True), file=sys.stderr)
        else:
            identity = json.loads(base64.b64decode(args.identity_b64, validate=True))
            package(args.staged, args.summary, policy, identity, args.provenance, args.out)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise ValidationError(f'Invalid composition input/metadata: {exc}') from exc
    return 0


if __name__ == '__main__':
    raise SystemExit(run_cli(main))
