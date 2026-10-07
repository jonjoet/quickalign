#!/usr/bin/env python3
"""Check independent integer truth, indexed table and expanded floating-point plots."""
import argparse
import base64
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import shlex
import sys

COLUMNS = ['contig', 'pos', 'ref', 'pileup_depth', 'acgt_depth'] + [
    f'{base}_{strand}' for base in ('A', 'C', 'G', 'T', 'N', 'DEL', 'SKIP') for strand in ('fwd', 'rev')]
STAGES = ['SAMTOOLS_COMPOSITION_PILEUP', 'COMPOSITION_SUMMARY', 'HTSLIB_COMPOSITION_COUNTS',
          'UCSC_COMPOSITION_BIGWIG', 'COMPOSITION_PRODUCTS']
PINS = {
    'samtools': ('1.22.1', 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'),
    'gzip': (None, 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0@sha256:23dc2c29f457a448a0d341fb97b2632a2c8004925214cb6420562a5b12adf8a2'),
    'bgzip': ('1.22.1', 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'),
    'tabix': ('1.22.1', 'quay.io/biocontainers/htslib:1.22.1--h566b1c6_0@sha256:ff9d466929dc2d587128afc213fc4516d936ccc5e7fa39f39d3769f76b471293'),
    'python': (None, 'localhost/quickalign-utils:0.1.0'),
    'ucsc-bedgraphtobigwig': ('482', 'quay.io/biocontainers/ucsc-bedgraphtobigwig:482--hdc0a859_0@sha256:40ace9b457123ecd48fc58497b3bf1a1e7c39938f36752bcc8d4bf7a488ec31a')}


def task_rows(run):
    with (run / 'trace.tsv').open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def stage_name(row):
    return row['name'].split(':')[-1].split(' (')[0]


def shell_argv(path):
    """Compare literal executed tool lines, excluding redirects and pipeline syntax."""
    commands = []
    executables = {'samtools', 'gzip', 'qa_composition.py', 'bgzip', 'tabix', 'cut', 'env', 'bedGraphToBigWig'}
    for line in path.read_text().splitlines():
        if line.strip().split(' ', 1)[0] not in executables:
            continue
        tokens = shlex.split(line)
        # Split at pipes, preserving quoted argument bytes.
        pieces = [[]]
        for token in tokens:
            if token == '|':
                pieces.append([])
            else:
                pieces[-1].append(token)
        for argv in pieces:
            stop = next((i for i, token in enumerate(argv) if token in ('>', '2>', '>>')), len(argv))
            commands.append(argv[:stop])
    return commands


def exchange(metadata, identity, run):
    assert set(metadata) == {'schema', 'schema_version', 'kind', 'reference_id', 'track_id', 'technology', 'layout',
        'source', 'policy', 'tools', 'commands', 'counts', 'status', 'files', 'fraction_status'}, 'frozen metadata keys'
    assert metadata['schema'] == 'quickalign-mixed-product' and type(metadata['schema_version']) is int and metadata['schema_version'] == 1
    assert metadata['kind'] == 'composition' and metadata['technology'] == identity['technology'] and metadata['layout'] == identity['layout']
    assert all(type(metadata[k]) is str for k in ('schema', 'kind', 'reference_id', 'track_id', 'technology', 'layout', 'source', 'status', 'fraction_status'))
    assert type(metadata['policy']) is dict and type(metadata['counts']) is dict
    assert all(type(v) is int and v >= 0 for v in metadata['counts'].values()), 'integer counts, not booleans'
    assert all(type(metadata['policy'][k]) is int for k in ('min_mapping_quality', 'min_base_quality', 'exclude_flags', 'max_depth_argument'))
    assert all(type(metadata['policy'][k]) is bool for k in ('baq', 'count_orphans', 'reverse_del'))
    assert all(type(metadata['policy'][k]) is str for k in ('overlap_policy', 'positions', 'fraction_denominator'))
    rows = [row for row in task_rows(run) if row['name'].endswith(f" ({identity['id']})")]
    assert len(rows) == 5 and {stage_name(row) for row in rows} == set(STAGES), 'five assignment-specific stages'
    stage_files = {stage_name(row): Path(row['workdir']) / 'versions.yml' for row in rows}
    owned = [json.loads(line) for line in (run / 'results/owned-versions.jsonl').read_text().splitlines()]
    entries = [record for record in owned if record['id'] == identity['id']]
    assert len(entries) == 1 and set(entries[0]) == {'id', 'versions'}
    versions = entries[0]['versions']
    assert type(versions) is list and len(versions) == 5 and all(type(path) is str for path in versions)
    assert {Path(path).resolve() for path in versions} == {path.resolve() for path in stage_files.values()}, 'owned versions must be this assignment trace files'
    observed_versions = {}
    for row in rows:
        lines = stage_files[stage_name(row)].read_text().splitlines()
        assert lines[0] == '"' + row['name'].split(' (')[0] + '":', 'version stage identity'
        for line in lines[1:]:
            key, value = line.strip().split(': ', 1)
            assert value and (key not in observed_versions or observed_versions[key] == value)
            observed_versions[key] = value
    tools = metadata['tools']
    assert type(tools) is list and len(tools) == len(PINS) and {tool['name'] for tool in tools} == set(PINS)
    assert tools == sorted(tools, key=lambda tool: (tool['name'], tool['image']))
    for tool in tools:
        assert set(tool) == {'name', 'version', 'image'} and all(type(v) is str and v for v in tool.values())
        version, image = PINS[tool['name']]
        assert tool['image'] == image and tool['version'] == observed_versions[tool['name']]
        assert version is None or tool['version'] == version, 'tool version pin'
    commands = metadata['commands']
    assert type(commands) is list and commands
    for command in commands:
        assert type(command) is dict and set(command) == {'stage', 'argv'} and command['stage'] in STAGES
        assert type(command['argv']) is list and command['argv'] and all(type(a) is str and a and not a.startswith('/') for a in command['argv'])
    assert [STAGES.index(command['stage']) for command in commands] == sorted(STAGES.index(command['stage']) for command in commands)
    for stage in STAGES:
        argv = [command['argv'] for command in commands if command['stage'] == stage]
        assert argv and argv == shell_argv(stage_files[stage].parent / '.command.sh'), 'recorded argv must equal actual shell literals: ' + stage
        for command in argv:
            if '--policy-b64' in command:
                assert json.loads(base64.b64decode(command[command.index('--policy-b64') + 1], validate=True)) == metadata['policy']
            if '--identity-b64' in command:
                assert json.loads(base64.b64decode(command[command.index('--identity-b64') + 1], validate=True)) == {k: metadata[k] for k in ('reference_id', 'track_id', 'technology', 'layout')}
            if command[0] == 'env':
                assert command[:5] == ['env', 'LC_ALL=C', 'sort', '-k1,1', '-k2,2n'], 'recorded C-locale sort'
    p = metadata['policy']
    assert [c['argv'] for c in commands if c['stage'] == STAGES[0]] == [
        ['samtools', 'mpileup', '-aa', '-A', '-B', '-d', '0', '-q', str(p['min_mapping_quality']), '-Q', str(p['min_base_quality']),
         '--ff', '1796', '--reverse-del', '-f', 'input/assembly.fasta', 'input/reads.bam'], ['gzip', '-1n']], 'canonical uncapped pileup argv'


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def table(path):
    with gzip.open(path, 'rt') as f:
        assert f.readline().rstrip('\n') == '#' + '\t'.join(COLUMNS), 'count table header'
        for row in csv.reader(f, delimiter='\t'):
            assert len(row) == 19, 'count table cardinality'
            values = list(map(int, row[3:]))
            assert min(values) >= 0 and sum(values[2:]) == values[0] and sum(values[2:10]) == values[1], 'exact denominators'
            yield row[0], int(row[1]), row[2], values


def plots(product, expanded, rows, contigs):
    # Independently expand each plot; tolerate float rounding only on these browser files.
    prefix = product.parent.name + '.' + product.name.removesuffix('.composition')
    expected = {(chrom, pos): counts for chrom, pos, _ref, counts in rows}
    plotted = {key: [None] * 4 for key, value in expected.items() if value[1] > 0}
    for bw in sorted(product.glob('*.bw')):
        name = bw.stem
        path = expanded / f'{prefix}.{name}.bedgraph'
        seen = set()
        with path.open() as f:
            for chrom, begin, end, value in csv.reader(f, delimiter='\t'):
                begin, end, value = int(begin), int(end), float(value)
                assert math.isfinite(value), 'nonfinite BigWig'
                assert 0 <= begin < end <= contigs[chrom], 'BigWig extent'
                for pos in range(begin + 1, end + 1):
                    assert (chrom, pos) not in seen, 'duplicate plot position'
                    seen.add((chrom, pos))
                    counts = expected[chrom, pos]
                    if name == 'depth':
                        target = counts[1]
                    else:
                        index = 'ACGT'.index(name)
                        assert counts[1] > 0, 'fraction interval at undefined site'
                        target = (counts[2 + 2 * index] + counts[3 + 2 * index]) / counts[1]
                        plotted[chrom, pos][index] = value
                    assert math.isclose(value, target, rel_tol=5e-6, abs_tol=5e-7), f'plot mismatch {name}:{chrom}:{pos}'
        required = set(expected) if name == 'depth' else {key for key, value in expected.items() if value[1] > 0}
        assert seen == required, 'missing/extra BigWig intervals'
    # Pinned bigWigToBedGraph writes six significant digits, in addition to
    # BigWig float32 rounding. These tolerances apply only to exported plots.
    for values in plotted.values():
        assert all(v is not None for v in values) and math.isclose(sum(values), 1, rel_tol=0, abs_tol=3e-6), 'expanded fractions sum'
    for _chrom, _pos, _ref, counts in rows:
        if counts[1]:
            assert math.isclose(sum((counts[2 + 2 * i] + counts[3 + 2 * i]) / counts[1] for i in range(4)), 1), 'fractions sum'


def products(run, input_dir, mode):
    inputs_path = input_dir / ('q9-inputs.json' if mode in ('q9', 'q10') else 'inputs.json')
    inputs = json.loads(inputs_path.read_text())
    truth = json.loads((input_dir / 'truth.json').read_text()) if mode != 'dense' else None
    found = sorted(run.glob('results/*/*.composition'))
    expected_paths = {run / 'results' / r['meta']['reference'] / (r['meta']['track_id'] + '.composition') for r in inputs}
    assert set(found) == expected_paths, 'one product for every assignment'
    owned = [json.loads(line) for line in (run / 'results/owned-versions.jsonl').read_text().splitlines()]
    assert len(owned) == len(inputs) and {item['id'] for item in owned} == {record['meta']['id'] for record in inputs}
    for product in found:
        metadata = json.loads((product / 'analysis.json').read_text())
        identity = next(r['meta'] for r in inputs if r['meta']['track_id'] + '.composition' == product.name and r['meta']['reference'] == product.parent.name)
        exchange(metadata, identity, run)
        assert metadata['reference_id'] == identity['reference'] and metadata['track_id'] == identity['track_id']
        assert metadata['source'] == 'canonical_full_bam' and metadata['status'] == 'complete'
        assert metadata['policy'] == dict(min_mapping_quality=20, min_base_quality=9 if mode == 'q9' else 10 if mode == 'q10' else 20,
             exclude_flags=1796, max_depth_argument=0, baq=False, count_orphans=True, reverse_del=True,
             overlap_policy='htslib_1.22.1_proper_pair_adjustment', positions='all_reference_positions', fraction_denominator='acgt_depth')
        files = {x['path']: x for x in metadata['files']}
        expected_files = {'counts.tsv.gz', 'counts.tsv.gz.tbi', 'depth.bw'}
        if metadata['fraction_status'] == 'available':
            expected_files |= {b + '.bw' for b in 'ACGT'}
        else:
            assert metadata['fraction_status'] == 'no_usable_bases'
        assert set(files) == expected_files and {p.name for p in product.iterdir()} == expected_files | {'analysis.json'}
        assert [x['path'] for x in metadata['files']] == sorted(files)
        for name, file_record in files.items():
            assert set(file_record) == {'path', 'size', 'sha256'} and type(file_record['size']) is int and file_record['size'] > 0
            assert type(file_record['sha256']) is str and re.fullmatch('[0-9a-f]{64}', file_record['sha256'])
            path = product / name
            assert not path.is_symlink() and path.is_file()
            assert file_record['size'] == path.stat().st_size and file_record['sha256'] == digest(path)
        rows = list(table(product / 'counts.tsv.gz'))
        rowmap = {(chrom, pos): values for chrom, pos, _ref, values in rows}
        contigs = {}
        for chrom, pos, _ref, _values in rows:
            contigs[chrom] = pos
        record = next(r for r in inputs if r['meta']['id'] == identity['id'])
        fai_contigs = [(f[0], int(f[1])) for line in Path(record['fai']).read_text().splitlines() if (f := line.split('\t'))]
        assert [(c, p) for c, p, _, _ in rows] == [(c, p) for c, length in fai_contigs for p in range(1, length + 1)], 'all reference positions/order'
        counts = dict(reference_positions=len(rows), acgt_positions=sum(v[1] > 0 for v in rowmap.values()),
                      pileup_observations=sum(v[0] for v in rowmap.values()), acgt_observations=sum(v[1] for v in rowmap.values()))
        assert metadata['counts'] == counts, 'product totals'
        if mode == 'default' and identity['track_id'] == 'mixture':
            for kind in ('agree', 'tie', 'deletion', 'skip'):
                assert {item['hash_bit'] for item in truth['overlap_oracles'] if item['hash_case'] == kind} == {0, 1}, 'both hash outcomes exercised'
            for item in truth['counts']:
                expected = item['counts']
                assert rowmap[item['contig'], item['pos']] == [sum(expected), sum(expected[:8]), *expected], f"hand counts {item['contig']}:{item['pos']}"
            assert rowmap['z:part', 1][:2] == [12000, 12000]
            assert rowmap['z:part', 2][:2] == [12, 12] and rowmap['z:part', 2][4] == 2, 'uncalled alternatives retained'
        elif mode == 'q9':
            oracle = {('z:part', 1): [1, 0] + [0] * 12, ('z:part', 2): [0] * 10 + [1, 0, 0, 0], ('z:part', 3): [1, 0] + [0] * 12}
            for key, values in rowmap.items():
                wanted = oracle.get(key, [0] * 14)
                assert values == [sum(wanted), sum(wanted[:8]), *wanted], 'Q9 gap oracle'
        elif mode == 'q10' or (mode == 'default' and identity['track_id'] in ('zero', 'empty', 'unmapped')):
            assert all(values == [0] * 16 for values in rowmap.values()), 'no usable group must be zero'
            assert metadata['fraction_status'] == 'no_usable_bases'
        else:
            assert mode == 'dense'
            assert max(v[1] for v in rowmap.values()) > 8000, 'full-depth dense locus above default cap'
            # The shared source's original 4M pairs yield 1.2G aligned bases; proper
            # overlap adjustment may reduce usable counts, never assume caller DP.
            assert counts['reference_positions'] > 0 and counts['acgt_observations'] > 0
        prefix = product.parent.name + '.' + product.name.removesuffix('.composition')
        indexed = (run / 'expanded' / (prefix + '.indexed.tsv')).read_text().splitlines()
        with gzip.open(product / 'counts.tsv.gz', 'rt') as f:
            lines = f.read().splitlines()[1:]
        assert indexed == lines, 'tabix BED query includes colon contigs and all zero sites'
        plots(product, run / 'expanded', rows, contigs)


def metrics(run, input_dir, mode):
    trace = task_rows(run)
    n = len(json.loads((input_dir / ('q9-inputs.json' if mode in ('q9', 'q10') else 'inputs.json')).read_text()))
    assert len(trace) == 5 * n, 'exact task/assignment cardinality'
    measurements = []
    for row in trace:
        stage = row['name'].split(':')[-1].split(' (')[0]
        assert stage in STAGES and row['status'] == 'COMPLETED' and row['exit'] == '0', 'production chain task success'
        assert row['peak_rss'].isdigit() and int(row['peak_rss']) > 0, 'missing sampled RSS'
        assert row['realtime'].isdigit() and row['duration'].isdigit() and int(row['duration']) > 0, 'missing task runtime/duration'
        work = Path(row['workdir'])
        for name in ('.command.sh', '.command.run', '.command.out', '.command.err', '.exitcode'):
            assert (work / name).is_file(), 'missing task evidence ' + name
        measurements.append(dict(stage=stage, task=row['name'], workdir=str(work), realtime_ms=int(row['realtime']), duration_ms=int(row['duration']),
                                 sampled_peak_rss_bytes=int(row['peak_rss']),
                                 files=[dict(path=str(p), size=p.stat().st_size) for p in sorted(work.rglob('*')) if p.is_file()]))
        if stage == 'COMPOSITION_SUMMARY':
            summary = json.loads((work / 'summary' / 'summary.json').read_text())
            assert summary['metrics']['maximum_line_bytes'] > 0 and summary['metrics']['uncompressed_pileup_bytes'] > 0
            measurements[-1]['pileup_converter'] = summary['metrics']
    assert all(sum(m['stage'] == stage for m in measurements) == n for stage in STAGES)
    (run / 'resource-measurements.json').write_text(json.dumps(dict(
        method='Nextflow task monitor sampled peak_rss (bytes), raw trace realtime and duration (milliseconds); realtime may be 0 for subsecond tasks at monitor resolution, duration includes launch/cleanup; RSS is not an exact kernel maximum',
        converter='streamed gzip bytes and deepest binary line including newline; wall elapsed and bytes/second measured by converter',
        tasks=measurements), sort_keys=True, indent=2) + '\n')


def negative(run, name):
    expected = {'conflicting_args': 'SAMTOOLS_COMPOSITION_PILEUP: task.ext.args conflicts with composition policy',
                'bad_policy': 'Invalid composition quality threshold',
                'caller_key': 'Composition policy has missing or unknown keys'}[name]
    assert expected in (run / 'console.log').read_text(), 'specific actual Nextflow guard diagnostic'
    rows = task_rows(run) if (run / 'trace.tsv').exists() else []
    assert not any(row['status'] in ('COMPLETED', 'RUNNING', 'CACHED') for row in rows), 'negative executed a tool task'
    assert not list((run / 'work').glob('*/*/.exitcode')), 'negative actually launched a task shell'
    assert not list((run / 'results').glob('*/*.composition')), 'negative produced a successful product'
    print('PASS specific guard rejection and no executed tool tasks')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('inputs', type=Path)
    parser.add_argument('--mode', choices=['default', 'q9', 'q10', 'dense'], default='default')
    parser.add_argument('--negative', choices=['conflicting_args', 'bad_policy', 'caller_key'])
    args = parser.parse_args()
    if args.negative:
        negative(args.run, args.negative)
        sys.exit(0)
    products(args.run, args.inputs, args.mode)
    metrics(args.run, args.inputs, args.mode)
    print('PASS independent counts, table/index, numeric BigWigs, metadata and resource evidence')
