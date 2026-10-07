#!/usr/bin/env python3
"""Derive observation products from one untouched FreeBayes VCF (stdlib only)."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import re
import shutil
from decimal import Decimal, localcontext
from pathlib import Path

from qa_common import SAFE_TOKEN, ValidationError, run_cli

FREEBAYES_IMAGE = 'quay.io/biocontainers/freebayes:1.3.10--h3752d28_1@sha256:212b2e7182fec427e0d6956ac8e9636e87de9a19c92cb7a20326a9ce8f99a9c6'
SAMTOOLS_IMAGE = 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'
HTSLIB_IMAGE = 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'
UTILS_IMAGE = 'localhost/quickalign-utils:0.1.0'
DERIVED_KEYS = {'min_depth', 'min_alt_count', 'min_alt_fraction', 'min_alt_strand'}
POLICY_KEYS = DERIVED_KEYS | {'min_mapping_quality', 'min_base_quality', 'exclude_flags',
    'use_best_n_alleles', 'haplotype_length', 'mode', 'coverage_limit', 'overlap_policy', 'read_group_policy'}
TSV_FIELDS = ['contig', 'pos', 'ref', 'alt', 'source_record', 'source_alt', 'dp', 'ro', 'ao',
    'alt_forward', 'alt_reverse', 'observed_alt_fraction', 'site_qual', 'accepted', 'reasons']
PRODUCT_FILES = {'native.vcf', 'native.stderr.log', 'alleles.tsv.gz', 'accepted.vcf.gz', 'accepted.vcf.gz.tbi'}
REQUIRED_HEADERS = {('FORMAT', 'DP'): ('1', 'Integer'), ('FORMAT', 'RO'): ('1', 'Integer'),
    ('FORMAT', 'AO'): ('A', 'Integer'), ('INFO', 'SAF'): ('A', 'Integer'), ('INFO', 'SAR'): ('A', 'Integer')}


def validate_policy(policy: dict, *, derived: bool = False) -> dict:
    keys = DERIVED_KEYS if derived else POLICY_KEYS
    if not isinstance(policy, dict) or set(policy) != keys:
        raise ValidationError('Caller policy has missing or unknown keys')
    limits = {'min_depth': (1, 2147483647), 'min_alt_count': (1, 2147483647),
        'min_alt_strand': (0, 2147483647), 'min_mapping_quality': (0, 255), 'min_base_quality': (1, 93)}
    for key, (low, high) in limits.items():
        if key in keys and (type(policy[key]) is not int or not low <= policy[key] <= high):
            raise ValidationError(f'Caller policy {key} must be an integer in {low}..{high}')
    fraction = policy['min_alt_fraction']
    if not isinstance(fraction, str) or re.fullmatch(r'(0\.[0-9]{0,11}[1-9]|1)', fraction) is None:
        raise ValidationError('Caller policy min_alt_fraction must be a canonical decimal string')
    if not derived:
        for key, value in {'exclude_flags': 1796, 'use_best_n_alleles': 0, 'haplotype_length': 3,
                'mode': 'pooled-continuous', 'coverage_limit': None, 'overlap_policy': 'freebayes_native',
                'read_group_policy': 'track_id'}.items():
            if type(policy[key]) is not type(value) or policy[key] != value:
                raise ValidationError(f'Caller policy {key} must be {value!r}')
    return policy


def read_fasta(path: Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            if name is not None:
                sequences[name] = ''.join(chunks).upper()
            words = line[1:].split()
            if not words or words[0] in sequences or words[0] == name:
                raise ValidationError('FASTA has an empty or duplicate contig identifier')
            name, chunks = words[0], []
        elif line:
            if name is None or re.fullmatch(r'[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+', line) is None:
                raise ValidationError('FASTA contains invalid sequence')
            chunks.append(line)
    if name is not None:
        sequences[name] = ''.join(chunks).upper()
    if not sequences or any(not seq for seq in sequences.values()):
        raise ValidationError('FASTA contains no sequence or an empty contig')
    return sequences


def header_attributes(text: str) -> dict[str, str]:
    """Split structured VCF metadata at commas outside quoted descriptions."""
    parts = []
    start, quoted, escaped = 0, False, False
    for index, char in enumerate(text):
        if escaped:
            escaped = False
        elif quoted and char == '\\':
            escaped = True
        elif char == '"':
            quoted = not quoted
        elif char == ',' and not quoted:
            parts.append(text[start:index])
            start = index + 1
    if quoted or escaped:
        raise ValidationError('Unterminated quoted VCF header attribute')
    parts.append(text[start:])
    result = {}
    for part in parts:
        if '=' not in part:
            raise ValidationError('Malformed structured VCF header')
        key, value = part.split('=', 1)
        if key in result:
            raise ValidationError('Duplicate VCF header attribute')
        result[key] = value
    return result


def integer(text: str, field: str) -> int:
    if re.fullmatch(r'[0-9]+', text) is None:
        raise ValidationError(f'Invalid nonnegative integer in {field}')
    return int(text)


def count_array(text: str, number: int, field: str) -> list[int]:
    parts = text.split(',')
    if len(parts) != number:
        raise ValidationError(f'{field} Number=A cardinality does not match ALT')
    return [integer(part, field) for part in parts]


def fraction_string(ao: int, dp: int) -> str:
    if not dp:
        return 'NA'
    with localcontext() as context:
        context.prec = 20
        return format(Decimal(ao) / Decimal(dp), 'f')


def acceptance(dp: int, ao: int, forward: int, reverse: int, filt: str, policy: dict) -> list[str]:
    # Integer cross multiplication: neither observed-fraction serialization nor float arithmetic participates.
    numerator, denominator = Decimal(policy['min_alt_fraction']).as_integer_ratio()
    reasons = []
    if filt not in {'.', 'PASS'}:
        reasons.append('native_filter')
    if dp < policy['min_depth']:
        reasons.append('depth')
    if ao < policy['min_alt_count']:
        reasons.append('alt_count')
    if not dp or ao * denominator < numerator * dp:
        reasons.append('alt_fraction')
    if min(forward, reverse) < policy['min_alt_strand']:
        reasons.append('alt_strand')
    if not dp:
        reasons.append('zero_depth')
    return reasons


def derived_header(sequences: dict[str, str], policy: dict) -> str:
    lines = ['##fileformat=VCFv4.2', '##source=quickalign-observation-derivation',
        '##quickalignAcceptance=' + json.dumps(policy, sort_keys=True, separators=(',', ':')),
        '##quickalignMeaning=Filtered alternate-observation fraction (AO/DP); not a genotype frequency or clone abundance.']
    for name, seq in sequences.items():
        lines.append(f'##contig=<ID={name},length={len(seq)}>')
    definitions = [('DP', 'Integer', 'Native FORMAT/DP; includes unreported observations'),
        ('RO', 'Integer', 'Native FORMAT/RO'), ('AO', 'Integer', 'Native FORMAT/AO for this ALT'),
        ('AF', 'Float', 'Observed ALT fraction FORMAT/AO divided by FORMAT/DP; not genotype AF'),
        ('SAF', 'Integer', 'Native INFO/SAF for this ALT'), ('SAR', 'Integer', 'Native INFO/SAR for this ALT'),
        ('SOURCE_RECORD', 'Integer', 'One-based native record ordinal'),
        ('SOURCE_ALT', 'Integer', 'One-based native ALT ordinal'),
        ('SITE_QUAL', 'Float', 'Native site QUAL; context only, not allele confidence')]
    for name, kind, description in definitions:
        lines.append(f'##INFO=<ID=QA_{name},Number=1,Type={kind},Description="{description}">')
    lines.append('##FILTER=<ID=PASS,Description="Passes declared observation acceptance rules">')
    lines.append('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
    return '\n'.join(lines) + '\n'


def ref_diagnostic(kind: str, record: int, chrom: str, pos: int, ref: str, window: str) -> str:
    def excerpt(text):
        return repr(text[:40]) + (' (truncated)' if len(text) > 40 else '')
    message = (f'VCF REF {kind} at record {record}, contig {excerpt(chrom)}, POS {pos}, '
        f'REF length {len(ref)}: native REF {excerpt(ref)}; FASTA {excerpt(window)}')
    differences = [(a, b) for a, b in zip(ref.upper(), window) if a != b]
    if kind == 'sequence mismatch' and differences and all(a == 'N' and b not in 'ACGTN' for a, b in differences):
        message += '; native N opposite non-ACGTN FASTA ambiguity; exact REF matching required'
    return message


def summarize(native: Path, stderr: Path, fasta: Path, sample: str, policy: dict, out: Path) -> dict:
    validate_policy(policy, derived=True)
    if SAFE_TOKEN.fullmatch(sample) is None:
        raise ValidationError('Expected sample must be a safe track_id')
    if 'could not find sample matching read group' in stderr.read_text().lower():
        raise ValidationError('FreeBayes could not find sample matching read group (even if exit status was zero)')
    sequences = read_fasta(fasta)
    order = {name: i for i, name in enumerate(sequences)}
    definitions: dict[tuple[str, str], tuple[str, str]] = {}
    contigs = set()
    header_seen = False
    format_seen = False
    previous = (-1, 0)
    counts = {'native_records': 0, 'native_alts': 0, 'accepted_alts': 0}
    out.mkdir(parents=True, exist_ok=True)
    with native.open() as source, (out / 'accepted.vcf').open('w') as accepted, \
            (out / 'alleles.tsv.gz').open('wb') as binary, gzip.GzipFile(fileobj=binary, mode='wb', filename='', mtime=0) as table:
        accepted.write(derived_header(sequences, policy))
        table.write(('\t'.join(TSV_FIELDS) + '\n').encode())
        for line in source:
            line = line.rstrip('\r\n')
            if line.startswith('##'):
                if header_seen:
                    raise ValidationError('VCF metadata follows column header')
                if line.startswith('##fileformat='):
                    if format_seen or line not in {'##fileformat=VCFv4.1', '##fileformat=VCFv4.2', '##fileformat=VCFv4.3'}:
                        raise ValidationError('Invalid VCF fileformat')
                    format_seen = True
                match = re.fullmatch(r'##(INFO|FORMAT|contig)=<(.*)>', line)
                if match:
                    kind, attributes = match.groups()
                    fields = header_attributes(attributes)
                    name = fields.get('ID')
                    if not name:
                        raise ValidationError('VCF header definition has no ID')
                    if kind == 'contig':
                        if name in contigs or name not in sequences:
                            raise ValidationError('Unknown or duplicate VCF contig')
                        if 'length' in fields and integer(fields['length'], 'contig length') != len(sequences[name]):
                            raise ValidationError('VCF contig length differs from FASTA')
                        contigs.add(name)
                    else:
                        key = (kind, name)
                        if key in definitions:
                            raise ValidationError('Duplicate INFO/FORMAT header definition')
                        definitions[key] = (fields.get('Number', ''), fields.get('Type', ''))
                continue
            if line.startswith('#'):
                fields = line.split('\t')
                if header_seen or fields != ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', sample]:
                    raise ValidationError(f'Native VCF must have exactly one sample equal to track_id {sample!r}')
                if not format_seen or any(definitions.get(key) != value for key, value in REQUIRED_HEADERS.items()):
                    raise ValidationError('VCF missing mandatory count header or wrong Number/Type schema')
                header_seen = True
                continue
            if not header_seen:
                raise ValidationError('VCF record precedes valid column header')
            fields = line.split('\t')
            if len(fields) != 10:
                raise ValidationError('VCF record must contain exactly ten columns')
            chrom, pos_text, _, ref, alt_text, qual, filt, info_text, fmt, sample_text = fields
            pos = integer(pos_text, 'POS')
            if chrom not in sequences or chrom not in contigs:
                raise ValidationError('VCF record contig missing from FASTA/header')
            key = (order[chrom], pos)
            if key < previous:
                raise ValidationError('VCF records are out of reference/POS order')
            previous = key
            alts = alt_text.split(',')
            if any(re.fullmatch(r'[ACGTNacgtn]+', allele) is None for allele in [ref, *alts]):
                raise ValidationError('Unsupported VCF allele: expected literal A/C/G/T/N sequence')
            if len(set(alts)) != len(alts) or ref in alts:
                raise ValidationError('Duplicate ALT or ALT equal to REF')
            window = sequences[chrom][pos-1:pos-1+len(ref)] if pos >= 1 else ''
            if pos < 1 or pos - 1 + len(ref) > len(sequences[chrom]):
                raise ValidationError(ref_diagnostic('extent outside FASTA', counts['native_records'] + 1, chrom, pos, ref, window))
            if window != ref.upper():
                raise ValidationError(ref_diagnostic('sequence mismatch', counts['native_records'] + 1, chrom, pos, ref, window))
            if qual != '.':
                try:
                    if re.fullmatch(r'[+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?', qual) is None \
                            or not math.isfinite(float(qual)) or Decimal(qual) < 0:
                        raise ValueError
                except (ValueError, ArithmeticError) as exc:
                    raise ValidationError('Invalid VCF site QUAL') from exc
            if not filt or any(not token or re.search(r'\s', token) for token in filt.split(';')):
                raise ValidationError('Invalid VCF FILTER field')
            info = {}
            for item in info_text.split(';'):
                name, _, value = item.partition('=')
                if not name or name in info:
                    raise ValidationError('Duplicate or empty VCF INFO field')
                info[name] = value
            names, values = fmt.split(':'), sample_text.split(':')
            if len(names) != len(values) or len(set(names)) != len(names):
                raise ValidationError('Malformed FORMAT/sample cardinality')
            sample_fields = dict(zip(names, values))
            if not {'AO', 'DP', 'RO'} <= sample_fields.keys() or not {'SAF', 'SAR'} <= info.keys():
                raise ValidationError('VCF missing mandatory count field')
            # Validate all declared Number=A fields, including native annotations we do not relabel.
            for kind, data in [('INFO', info), ('FORMAT', sample_fields)]:
                for name, value in data.items():
                    if definitions.get((kind, name), ('', ''))[0] == 'A' and len(value.split(',')) != len(alts):
                        raise ValidationError(f'{kind}/{name} Number=A cardinality does not match ALT')
            dp, ro = integer(sample_fields['DP'], 'FORMAT/DP'), integer(sample_fields['RO'], 'FORMAT/RO')
            aos = count_array(sample_fields['AO'], len(alts), 'FORMAT/AO')
            forwards = count_array(info['SAF'], len(alts), 'INFO/SAF')
            reverses = count_array(info['SAR'], len(alts), 'INFO/SAR')
            if ro > dp or sum(aos) + ro > dp:
                raise ValidationError('Reported observation counts exceed FORMAT/DP')
            counts['native_records'] += 1
            record = counts['native_records']
            for ordinal, (alt, ao, forward, reverse) in enumerate(zip(alts, aos, forwards, reverses), 1):
                if ao > dp or forward + reverse != ao:
                    raise ValidationError('AO exceeds DP or INFO/SAF+SAR differs from FORMAT/AO')
                reasons = acceptance(dp, ao, forward, reverse, filt, policy)
                fraction = fraction_string(ao, dp)
                row = [chrom, pos, ref, alt, record, ordinal, dp, ro, ao, forward, reverse, fraction,
                    qual, str(not reasons).lower(), ';'.join(reasons)]
                table.write(('\t'.join(map(str, row)) + '\n').encode())
                counts['native_alts'] += 1
                if not reasons:
                    counts['accepted_alts'] += 1
                    derived_info = [('DP', dp), ('RO', ro), ('AO', ao), ('AF', fraction), ('SAF', forward),
                        ('SAR', reverse), ('SOURCE_RECORD', record), ('SOURCE_ALT', ordinal)]
                    if qual != '.':
                        derived_info.append(('SITE_QUAL', qual))
                    text = ';'.join(f'QA_{name}={value}' for name, value in derived_info)
                    accepted.write(f'{chrom}\t{pos}\tqa{record}a{ordinal}\t{ref}\t{alt}\t.\tPASS\t{text}\n')
        if not header_seen:
            raise ValidationError('Native VCF missing single-sample column header')
    (out / 'summary.json').write_text(json.dumps(counts, sort_keys=True) + '\n')
    return counts


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def package(meta: dict, policy: dict, inputs: Path, provenance: list[Path], out: Path) -> dict:
    validate_policy(policy)
    if set(meta) != {'id', 'track_id', 'label', 'technology', 'layout', 'read_names', 'reference'}:
        raise ValidationError('Caller tmeta has missing or extra keys')
    if any(not isinstance(meta[k], str) or SAFE_TOKEN.fullmatch(meta[k]) is None for k in ['id', 'track_id', 'reference']):
        raise ValidationError('Unsafe caller assignment identity')
    if meta['id'] != f"{meta['reference']}.{meta['track_id']}" or meta['technology'] not in {'illumina', 'nanopore'} or \
            meta['layout'] not in ({'single', 'paired', 'interleaved'} if meta['technology'] == 'illumina' else {'single'}):
        raise ValidationError('Invalid caller assignment technology/layout/id')
    counts = json.loads((inputs / 'summary.json').read_text())
    if set(counts) != {'native_records', 'native_alts', 'accepted_alts'} or any(type(v) is not int or v < 0 for v in counts.values()) \
            or not counts['accepted_alts'] <= counts['native_alts'] or not counts['native_records'] <= counts['native_alts']:
        raise ValidationError('Invalid caller summary counts')
    commands, tools = [], {}
    expected_stages = ['SAMTOOLS_CALLING_INPUT', 'FREEBAYES_CALL', 'FREEBAYES_SUMMARY', 'HTSLIB_CALLED_VARIANTS']
    for path, stage in zip(provenance, expected_stages, strict=True):
        data = json.loads(path.read_text())
        if set(data) != {'commands', 'tools'} or not data['commands'] or not data['tools']:
            raise ValidationError('Invalid caller stage provenance')
        for command in data['commands']:
            if set(command) != {'stage', 'argv'} or command['stage'] != stage or not command['argv'] or \
                    any(not isinstance(a, str) or '\x00' in a or re.search(r'(?:^|=)/|(?:^|[=/])\.\.(?:/|$)', a) for a in command['argv']):
                raise ValidationError('Invalid caller relative argv provenance')
            commands.append(command)
        for tool in data['tools']:
            if set(tool) != {'name', 'version', 'image'} or any(not isinstance(v, str) or not v for v in tool.values()):
                raise ValidationError('Invalid caller tool provenance')
            expected = {'freebayes': (FREEBAYES_IMAGE, '1.3.10'), 'samtools': (SAMTOOLS_IMAGE, '1.22.1'),
                'bgzip': (HTSLIB_IMAGE, '1.22.1'), 'tabix': (HTSLIB_IMAGE, '1.22.1'), 'python': (UTILS_IMAGE, None)}.get(tool['name'])
            if expected is None or tool['image'] != expected[0] or (expected[1] and tool['version'] != expected[1]):
                raise ValidationError('Caller tool version/image differs from approved pin')
            key = (tool['name'], tool['image'])
            if key in tools and tools[key] != tool:
                raise ValidationError('Conflicting caller tool versions')
            tools[key] = tool
    # Capture native hash before copying; always verify the copy rather than trusting a copy operation.
    native_hash = sha256(inputs / 'native.vcf')
    out.mkdir(parents=True, exist_ok=False)
    files = []
    for name in sorted(PRODUCT_FILES):
        source = inputs / name
        # Nextflow stages fixed input names as symlinks. Copy their bytes into regular final files.
        if not source.is_file():
            raise ValidationError(f'Caller product is not a regular file: {name}')
        shutil.copyfile(source, out / name)
        files.append({'path': name, 'size': (out / name).stat().st_size, 'sha256': sha256(out / name)})
    if sha256(out / 'native.vcf') != native_hash:
        raise ValidationError('Native VCF changed during packaging')
    commands.append({'stage': 'FREEBAYES_PRODUCTS', 'argv': ['qa_freebayes.py', 'products', '--meta', 'meta.json',
        '--policy', 'policy.json', '--inputs', 'input', '--provenance', 'provenance/filter.json',
        'provenance/call.json', 'provenance/summary.json', 'provenance/compress.json', '--out', f"{meta['track_id']}.caller"]})
    data = {'schema': 'quickalign-mixed-product', 'schema_version': 1, 'kind': 'caller',
        'reference_id': meta['reference'], 'track_id': meta['track_id'], 'technology': meta['technology'],
        'layout': meta['layout'], 'source': 'canonical_full_bam', 'policy': policy,
        'tools': sorted(tools.values(), key=lambda t: (t['name'], t['image'])), 'commands': commands,
        'counts': counts, 'status': 'complete' if counts['accepted_alts'] else 'no_accepted_variants', 'files': files}
    (out / 'analysis.json').write_text(json.dumps(data, sort_keys=True, indent=2) + '\n')
    return data


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    summary = sub.add_parser('summary')
    for option in ['native', 'stderr', 'fasta', 'policy', 'out']:
        summary.add_argument('--' + option, required=True, type=Path)
    summary.add_argument('--sample', required=True)
    products = sub.add_parser('products')
    for option in ['meta', 'policy', 'inputs', 'out']:
        products.add_argument('--' + option, required=True, type=Path)
    products.add_argument('--provenance', required=True, nargs=4, type=Path)
    args = parser.parse_args(argv)
    try:
        policy = json.loads(args.policy.read_text())
        if args.action == 'summary':
            summarize(args.native, args.stderr, args.fasta, args.sample, policy, args.out)
        else:
            package(json.loads(args.meta.read_text()), policy, args.inputs, args.provenance, args.out)
    except (OSError, UnicodeError, ValueError) as exc:
        raise ValidationError(f'Cannot read/write caller product: {exc}') from exc
    return 0


if __name__ == '__main__':
    raise SystemExit(run_cli(main))
