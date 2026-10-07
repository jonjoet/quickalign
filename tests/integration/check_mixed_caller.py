#!/usr/bin/env python3
"""Validate actual caller output, native identity, independently constructed BAM truth and trace evidence."""
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()


def check(run):
    truth = json.loads((run / 'truth.json').read_text())
    inputs = json.loads((run / 'inputs.json').read_text())
    trace = list(csv.DictReader((run / 'results/trace.tsv').open(), delimiter='\t'))
    assert len(trace) == 5 * len(inputs), ('missing/duplicate caller tasks', len(trace), len(inputs))
    stages = ['SAMTOOLS_CALLING_INPUT', 'FREEBAYES_CALL', 'FREEBAYES_SUMMARY', 'HTSLIB_CALLED_VARIANTS', 'FREEBAYES_PRODUCTS']
    for stage in stages:
        rows = [r for r in trace if stage + ' (' in r['name']]
        assert len(rows) == len(inputs), (stage, rows)
        assert all(r['status'] == 'COMPLETED' and r['exit'] == '0' for r in rows), rows
        assert all(r['peak_rss'] not in {'', '-'} and int(r['peak_rss']) > 0 for r in rows), ('missing sampled RSS', stage)
    metrics = []
    for row in trace:
        work = Path(row['workdir'])
        required = ['.command.sh', '.command.run', '.command.out', '.command.err', '.exitcode']
        assert all((work / name).is_file() for name in required), work
        assert (work / '.exitcode').read_text().strip() == '0'
        sizes = [{'path': str(p.relative_to(work)), 'bytes': p.stat().st_size} for p in sorted(work.rglob('*')) if p.is_file()]
        metrics.append(dict(task=row['name'], workdir=str(work), realtime_ms=row['realtime'],
            sampled_peak_rss_bytes=row['peak_rss'], files=sizes))
    observations = {}
    for item in inputs:
        meta = item['meta']
        directory = run / 'results/products' / meta['reference'] / (meta['track_id'] + '.caller')
        assert set(p.name for p in directory.iterdir()) == {'analysis.json', 'native.vcf', 'native.stderr.log',
            'alleles.tsv.gz', 'accepted.vcf.gz', 'accepted.vcf.gz.tbi'}
        assert all(p.is_file() and not p.is_symlink() for p in directory.iterdir())
        analysis = json.loads((directory / 'analysis.json').read_text())
        assert analysis['schema'] == 'quickalign-mixed-product' and analysis['schema_version'] == 1
        assert analysis['source'] == 'canonical_full_bam'
        assert analysis['track_id'] == meta['track_id'] and analysis['reference_id'] == meta['reference']
        assert analysis['policy']['exclude_flags'] == 1796
        assert analysis['policy']['coverage_limit'] is None
        assert analysis['policy']['mode'] == 'pooled-continuous'
        for entry in analysis['files']:
            path = directory / entry['path']
            assert path.stat().st_size == entry['size'] and digest(path) == entry['sha256']
        native = run / 'results/native' / meta['id'] / 'native.vcf'
        assert digest(native) == digest(directory / 'native.vcf')
        call_rows = [r for r in trace if r['name'].endswith('FREEBAYES_CALL (' + meta['id'] + ')')]
        assert len(call_rows) == 1
        native_work = Path(call_rows[0]['workdir'])
        assert digest(native_work / 'native.vcf') == digest(native)
        assert (native_work / 'native.stderr.log').read_bytes() == (directory / 'native.stderr.log').read_bytes()
        assert (directory / 'native.stderr.log').read_bytes() == (native.parent / 'native.stderr.log').read_bytes()
        assert 'could not find sample matching read group' not in (directory / 'native.stderr.log').read_text().lower()
        columns = [l.split('\t') for l in native.read_text().splitlines() if l.startswith('#CHROM')]
        assert len(columns) == 1 and columns[0][9:] == [meta['track_id']]
        with gzip.open(directory / 'alleles.tsv.gz', 'rt') as handle:
            alleles = list(csv.DictReader(handle, delimiter='\t'))
        with gzip.open(directory / 'accepted.vcf.gz', 'rt') as handle:
            accepted = [l.rstrip('\n').split('\t') for l in handle if not l.startswith('#')]
        native_records = [l for l in native.read_text().splitlines() if not l.startswith('#')]
        assert analysis['counts'] == {'native_records': len(native_records), 'native_alts': len(alleles), 'accepted_alts': len(accepted)}
        assert len(accepted) == sum(a['accepted'] == 'true' for a in alleles)
        assert analysis['status'] == ('complete' if accepted else 'no_accepted_variants')
        call_argv = [c['argv'] for c in analysis['commands'] if c['stage'] == 'FREEBAYES_CALL']
        assert len(call_argv) == 1
        assert call_argv[0] == ['freebayes', '--fasta-reference', 'input/assembly.fasta', '--pooled-continuous',
            '--use-best-n-alleles', '0', '--haplotype-length', '3', '--min-mapping-quality', '20',
            '--min-base-quality', '20', '--min-coverage', '20', '--min-alternate-count', '5',
            '--min-alternate-fraction', '0.05', 'input/filtered.bam']
        observations[meta['track_id']] = alleles
        if not truth['dense']:
            expected = truth['groups'][meta['track_id']]
            assert bool(accepted) == expected['expected_nonempty'], meta
            filtered = run / 'results/filtered' / meta['id']
            assert int((filtered / 'count.txt').read_text()) == expected['usable_records']
            assert int((filtered / 'supplementary.txt').read_text()) == expected['supplementary_records']
            header = (filtered / 'header.sam').read_text().splitlines()
            platform = 'ILLUMINA' if meta['technology'] == 'illumina' else 'ONT'
            assert [h for h in header if h.startswith('@RG\t')] == [f"@RG\tID:{meta['track_id']}\tSM:{meta['track_id']}\tPL:{platform}"]
            assert digest(Path(item['bam'])) == (run / (meta['track_id'] + '.before.sha256')).read_text().split()[0]
            if expected['expected_nonempty']:
                at100 = [a for a in alleles if a['pos'] == '100' and a['ref'] == 'A']
                assert {a['alt'] for a in at100} == {'C', 'G', 'T'}, at100
                for a in at100:
                    assert int(a['ao']) == 40 and int(a['alt_forward']) == 20 and int(a['alt_reverse']) == 20
                at50 = [a for a in alleles if a['pos'] == '50' and a['ref'] == 'A']
                assert {a['alt'] for a in at50} == {'C', 'G', 'T'}, at50
                if meta['layout'] != 'paired':
                    # Origin-spanning primary plus overlapping supplementary segments add reference support.
                    assert all(int(a['ao']) == 30 and int(a['dp']) == 160 and int(a['ro']) == 70 for a in at50)
                for event, (low, high) in expected['event_intervals'].items():
                    events = [a for a in alleles if low <= int(a['pos']) <= high]
                    assert events, (meta['track_id'], event, alleles)
                    assert any(a['accepted'] == 'true' for a in events)
                for pos, counts in expected['origin_truth'].items():
                    rows = [a for a in alleles if a['pos'] == pos and a['alt'] == counts['alt']]
                    assert len(rows) == 1, (meta['track_id'], pos, rows)
                    assert int(rows[0]['ao']) == counts['ao'] and int(rows[0]['dp']) == counts['dp']
        else:
            # The same shared BAM/reference bytes remain unchanged; paths are evidence only.
            for key in ['bam', 'bai', 'fasta', 'fai']:
                assert digest(Path(item[key])) == truth['source'][key]['sha256']
    (run / 'observed-alleles.json').write_text(json.dumps(observations, indent=2) + '\n')
    (run / 'resource-file-metrics.json').write_text(json.dumps({'method': 'Nextflow task monitor sampled peak_rss; raw bytes, realtime milliseconds',
        'elapsed_seconds': int((run / 'elapsed.seconds').read_text()), 'tasks': metrics}, indent=2) + '\n')
    print(f'PASS: {len(inputs)} assignments, {len(trace)} production tasks; native hashes, indexed products and sampled RSS retained')


if __name__ == '__main__':
    check(Path(sys.argv[1]))
