#!/usr/bin/env python3
"""Check independent integer truth, indexed table and expanded floating-point plots."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

COLUMNS = ['contig', 'pos', 'ref', 'pileup_depth', 'acgt_depth'] + [
    f'{base}_{strand}' for base in ('A', 'C', 'G', 'T', 'N', 'DEL', 'SKIP') for strand in ('fwd', 'rev')]
STAGES = ['SAMTOOLS_COMPOSITION_PILEUP', 'COMPOSITION_SUMMARY', 'HTSLIB_COMPOSITION_COUNTS',
          'UCSC_COMPOSITION_BIGWIG', 'COMPOSITION_PRODUCTS']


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
    for product in found:
        metadata = json.loads((product / 'analysis.json').read_text())
        identity = next(r['meta'] for r in inputs if r['meta']['track_id'] + '.composition' == product.name and r['meta']['reference'] == product.parent.name)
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
        elif mode == 'q10' or (mode == 'default' and identity['track_id'] == 'zero'):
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
    with (run / 'trace.tsv').open() as f:
        trace = list(csv.DictReader(f, delimiter='\t'))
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


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('inputs', type=Path)
    parser.add_argument('--mode', choices=['default', 'q9', 'q10', 'dense'], default='default')
    args = parser.parse_args()
    products(args.run, args.inputs, args.mode)
    metrics(args.run, args.inputs, args.mode)
    print('PASS independent counts, table/index, numeric BigWigs, metadata and resource evidence')
