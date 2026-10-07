#!/usr/bin/env python3
"""Validate actual caller output, native identity, independently constructed BAM truth and trace evidence."""
import argparse
import re
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()


def sam_oracle(path, alleles):
    """Separate slow fixture oracle: expand CIGAR reference columns, counting both mates.

    Fixed allele identity/count assertions above are the primary oracle. This corroborates all
    emitted windows from literal SAM, independently of handwritten counts and production code.
    """
    reads = []
    for line in path.read_text().splitlines():
        if line.startswith('@'):
            continue
        fields = line.split('\t')
        flag, pos, mq = map(int, [fields[1], fields[3], fields[4]])
        if flag & 1796 or mq < 20:
            continue
        query, columns = 0, {}
        for length, op in re.findall(r'([0-9]+)([MIDNSHP=X])', fields[5]):
            size = int(length)
            if op in 'M=X':
                columns.update({pos + i: fields[9][query + i] for i in range(size)})
                pos += size
                query += size
            elif op == 'I':
                columns[pos - 1] += fields[9][query:query + size]
                query += size
            elif op == 'D':
                columns.update({pos + i: '' for i in range(size)})
                pos += size
            else:
                raise AssertionError(('unexpected fixture CIGAR', fields[5]))
        reads.append((flag, columns))
    for allele in alleles:
        start = int(allele['pos'])
        positions = range(start, start + len(allele['ref']))
        counts, strands = Counter(), Counter()
        for flag, columns in reads:
            if all(p in columns for p in positions):
                hap = ''.join(columns[p] for p in positions)
                counts[hap] += 1
                strands[hap, bool(flag & 16)] += 1
        want = (sum(counts.values()), counts[allele['ref']], counts[allele['alt']],
            strands[allele['alt'], False], strands[allele['alt'], True])
        assert tuple(int(allele[k]) for k in ['dp', 'ro', 'ao', 'alt_forward', 'alt_reverse']) == want, (path, allele, want)


def check(run, strand=0):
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
        assert analysis['policy']['min_alt_strand'] == strand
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
            assert len(native_records) == expected['native_records'] and len(alleles) == expected['native_alts']
            assert len(accepted) == expected['native_alts'] - (2 if strand and expected['expected_nonempty'] else 0)
            filtered = run / 'results/filtered' / meta['id']
            assert int((filtered / 'count.txt').read_text()) == expected['usable_records']
            assert int((filtered / 'supplementary.txt').read_text()) == expected['supplementary_records']
            header = (filtered / 'header.sam').read_text().splitlines()
            platform = 'ILLUMINA' if meta['technology'] == 'illumina' else 'ONT'
            assert [h for h in header if h.startswith('@RG\t')] == [f"@RG\tID:{meta['track_id']}\tSM:{meta['track_id']}\tPL:{platform}"]
            canonical_header = (run / (meta['track_id'] + '.canonical.header.sam')).read_text().splitlines()
            assert [h for h in header if not h.startswith('@RG\t')] == [h for h in canonical_header if not h.startswith('@RG\t')]
            filter_row = next(r for r in trace if r['name'].endswith('SAMTOOLS_CALLING_INPUT (' + meta['id'] + ')'))
            filter_work = Path(filter_row['workdir'])
            assert not (filter_work / 'filtered.tmp.bam').exists()
            header_argv = [c['argv'] for c in analysis['commands'] if c['stage'] == 'SAMTOOLS_CALLING_INPUT' and c['argv'][:2] == ['samtools', 'view'] and '-H' in c['argv']]
            assert header_argv == [['samtools', 'view', '--no-PG', '-H', 'input/reads.bam'], ['samtools', 'view', '--no-PG', '-H', 'filtered.tmp.bam']]
            assert digest(Path(item['bam'])) == (run / (meta['track_id'] + '.before.sha256')).read_text().split()[0]
            if expected['expected_nonempty']:
                at100 = [a for a in alleles if a['pos'] == '100' and a['ref'] == 'A']
                assert {a['alt'] for a in at100} == {'C', 'G', 'T'}, at100
                for a in at100:
                    assert tuple(int(a[k]) for k in ['dp', 'ro', 'ao', 'alt_forward', 'alt_reverse']) == (
                        180 if meta['layout'] == 'paired' else 120, 60 if meta['layout'] == 'paired' else 0, 40, 20, 20)
                at50 = [a for a in alleles if a['pos'] == '50' and a['ref'] == 'A']
                assert {a['alt'] for a in at50} == {'C', 'G', 'T'}, at50
                for a in at50:
                    extra = 60 if meta['layout'] == 'paired' and a['alt'] == 'C' else 0
                    assert tuple(int(a[k]) for k in ['dp', 'ro', 'ao', 'alt_forward', 'alt_reverse']) == (
                        220 if meta['layout'] == 'paired' else 160, 70, 30 + extra, 15 + extra // 2, 15 + extra // 2)
                for event, want in expected['event_truth'].items():
                    events = [a for a in alleles if int(a['pos']) == want['pos']]
                    assert len(events) == 1, (meta['track_id'], event, events)
                    a = events[0]
                    assert (a['ref'], a['alt']) == (want['ref'], want['alt']), (event, a, want)
                    assert tuple(int(a[k]) for k in ['dp', 'ro', 'ao', 'alt_forward', 'alt_reverse']) == (160, 120, 40, 20, 20)
                    assert a['accepted'] == 'true'
                assert {(int(a['pos']), a['ref'], a['alt']) for a in alleles} == {
                    (5, 'A', 'C'), (595, 'A', 'G'), *[(pos, 'A', alt) for pos in [50, 100] for alt in 'CGT'],
                    *[(e['pos'], e['ref'], e['alt']) for e in expected['event_truth'].values()]}
                sam_oracle(run / (meta['track_id'] + '.sam'), alleles)
                rejected = [a for a in alleles if a['accepted'] == 'false']
                assert {int(a['pos']) for a in rejected} == ({5, 595} if strand else set())
                assert all(a['reasons'] == 'alt_strand' for a in rejected)
                assert {(v[1], v[3], v[4]) for v in accepted} == {
                    (a['pos'], a['ref'], a['alt']) for a in alleles if a['accepted'] == 'true'}
                for pos, counts in expected['origin_truth'].items():
                    rows = [a for a in alleles if a['pos'] == pos and a['alt'] == counts['alt']]
                    assert len(rows) == 1, (meta['track_id'], pos, rows)
                    assert tuple(int(rows[0][k]) for k in ['dp', 'ro', 'ao', 'alt_forward', 'alt_reverse']) == (counts['dp'], 120, counts['ao'], counts['ao'], 0)
            queried = (run / 'index-queries' / (meta['track_id'] + '.region.txt')).read_text().splitlines()
            assert queried == ['\t'.join(v) for v in accepted if v[0] == 'chr:fixture' and v[1] == '50']
        else:
            # The same shared BAM/reference bytes remain unchanged; paths are evidence only.
            for key in ['bam', 'bai', 'fasta', 'fai']:
                assert digest(Path(item[key])) == truth['source'][key]['sha256']
    (run / 'observed-alleles.json').write_text(json.dumps(observations, indent=2) + '\n')
    (run / 'resource-file-metrics.json').write_text(json.dumps({'method': 'Nextflow task monitor sampled peak_rss; raw bytes, realtime milliseconds',
        'elapsed_seconds': int((run / 'elapsed.seconds').read_text()), 'tasks': metrics}, indent=2) + '\n')
    print(f'PASS: {len(inputs)} assignments, {len(trace)} production tasks; native hashes, indexed products and sampled RSS retained')


NEGATIVES = {
    'header': ('SAMTOOLS_CALLING_INPUT', 'canonical BAM must have exactly one expected RG ID/PL'),
    'foreign': ('SAMTOOLS_CALLING_INPUT', 'retained records have foreign or missing RG tags'),
    'missing': ('SAMTOOLS_CALLING_INPUT', 'retained records have foreign or missing RG tags'),
    'call_cap': ('FREEBAYES_CALL', 'ext.args conflicts with required uncapped pooled-continuous policy'),
    'call_reorder': ('FREEBAYES_CALL', 'ext.args conflicts with required uncapped pooled-continuous policy'),
    'filter_mask': ('SAMTOOLS_CALLING_INPUT', 'ext.args conflicts with required caller filter'),
    'index_bed': ('HTSLIB_CALLED_VARIANTS', 'ext.args must be -p vcf'),
    'numeric_string': (None, 'min_mapping_quality must be an integer'),
    'boolean': (None, 'min_depth must be an integer'),
    'missing_key': (None, 'missing or unknown keys'), 'extra_key': (None, 'missing or unknown keys'),
    'fraction_trailing': (None, 'min_alt_fraction must be a canonical decimal string'),
    'fraction_gstring': (None, 'min_alt_fraction must be a canonical decimal string'),
    'policy_cap': (None, 'coverage_limit must be null'),
}


def negative(run, kind):
    stage, diagnostic = NEGATIVES[kind]
    trace_path = run / ('negative-' + kind + '-results/trace.tsv')
    rows = list(csv.DictReader(trace_path.open(), delimiter='\t')) if trace_path.exists() else []
    assert int((run / ('negative-' + kind + '.exitcode')).read_text()) != 0
    actual_errors = []
    if kind in {'header', 'foreign', 'missing'}:
        failed = [r for r in rows if r['status'] == 'FAILED' and stage + ' (' in r['name']]
        assert len(failed) == 1, (kind, rows)
        path = Path(failed[0]['workdir']) / '.command.err'
        assert path.is_file() and diagnostic in path.read_text(), (kind, path)
        actual_errors.append(str(path))
    else:
        # ext.args rejects during process script construction; no shell task/error file exists.
        # Groovy policy errors occur before processes. Use the Nextflow exception log and trace.
        log = run / ('negative-' + kind + '.nextflow.log')
        assert diagnostic in log.read_text(), (kind, log)
        actual_errors.append(str(log))
    if stage:
        assert not any(stage + ' (' in r['name'] and r['status'] in {'COMPLETED', 'CACHED'} for r in rows), rows
    else:
        assert not rows, ('bad policy started tasks', kind, rows)
        log = (run / ('negative-' + kind + '.nextflow.log')).read_text()
        assert 'Submitted process' not in log and re.search(r'Task submit:.*process', log) is None
    (run / ('negative-' + kind + '.proof.json')).write_text(json.dumps(dict(kind=kind,
        diagnostic=diagnostic, actual_error_files=actual_errors, trace_rows=rows), indent=2) + '\n')
    print(f'PASS negative {kind}: actual diagnostic and task execution boundary')


def probe_report(run, *, validate=True, output=None):
    trace_path = run / 'results/trace.tsv'
    rows = list(csv.DictReader(trace_path.open(), delimiter='\t')) if trace_path.is_file() else []
    inputs = json.loads((run / 'inputs.json').read_text())
    report = []
    stages = ['SAMTOOLS_CALLING_INPUT', 'FREEBAYES_CALL', 'FREEBAYES_SUMMARY', 'HTSLIB_CALLED_VARIANTS', 'FREEBAYES_PRODUCTS']
    for item in inputs:
        meta = item['meta']
        facts = {}
        for stage in stages:
            selected = [r for r in rows if r['name'].endswith(stage + ' (' + meta['id'] + ')')]
            tasks = []
            for row in selected:
                work = Path(row['workdir']) if row['workdir'] not in {'', '-'} else None
                exit_path = work / '.exitcode' if work else None
                err_path = work / '.command.err' if work else None
                tasks.append(dict(trace=row, actual_exitcode=exit_path.read_text().strip() if exit_path and exit_path.is_file() else None,
                    actual_stderr=err_path.read_text() if err_path and err_path.is_file() else None,
                    exitcode_file=str(exit_path) if exit_path else None, stderr_file=str(err_path) if err_path else None))
            facts[stage] = dict(task_absent=not selected, observed_tasks=len(selected), tasks=tasks)
        native_data = dict(task_absent=facts['FREEBAYES_CALL']['task_absent'], native_file_absent=True)
        if facts['FREEBAYES_CALL']['observed_tasks'] == 1:
            work = Path(facts['FREEBAYES_CALL']['tasks'][0]['trace']['workdir'])
            native = work / 'native.vcf'
            if native.is_file():
                lines = native.read_text().splitlines()
                profiles = []
                for line in lines:
                    if line.startswith('#'):
                        continue
                    f = line.split('\t')
                    sample = dict(zip(f[8].split(':'), f[9].split(':')))
                    info = dict(v.split('=', 1) for v in f[7].split(';') if '=' in v)
                    profiles.append(dict(contig=f[0], pos=int(f[1]), ref=f[3], alts=f[4].split(','), dp=int(sample['DP']),
                        ro=int(sample['RO']), aos=list(map(int, sample['AO'].split(','))),
                        forwards=list(map(int, info['SAF'].split(','))), reverses=list(map(int, info['SAR'].split(',')))))
                native_data = dict(native_file_absent=False, native_path=str(native), native_sha256=digest(native),
                    header=[l for l in lines if l.startswith('#')], raw_records=[l for l in lines if not l.startswith('#')],
                    profiles=profiles, stderr=(work / 'native.stderr.log').read_text(),
                    commands=json.loads((work / 'call.json').read_text())['commands'])
        report.append(dict(track_id=meta['track_id'], meta=meta, stages=facts, native=native_data))
    truth = json.loads((run / 'probe-truth.json').read_text())
    pipeline_exit = int((run / 'probe.exitcode').read_text())
    destination = output if output else run
    data = dict(source_run=str(run), truth=truth, pipeline_exit=pipeline_exit, assignments=report,
        collection_only=not validate, contract_gate_passed=False)
    (destination / 'iupac-probe-report.json').write_text(json.dumps(data, indent=2) + '\n')
    if not validate:
        print('Collected trace/actual exits/diagnostics/absent tasks separately; no gate verdict')
        return
    assert len(report) == 1 and report[0]['track_id'] == truth['track_id'], ('probe cardinality', report)
    result = report[0]
    def single(stage):
        fact = result['stages'][stage]
        assert fact['observed_tasks'] == 1, (stage, fact)
        return fact['tasks'][0]
    for stage in ['SAMTOOLS_CALLING_INPUT', 'FREEBAYES_CALL']:
        task = single(stage)
        assert (task['trace']['status'], task['trace']['exit'], task['actual_exitcode']) == ('COMPLETED', '0', '0'), task
    native = result['native']
    assert not native['native_file_absent'] and native['profiles'] == truth['native_records'], ('STOP: unexpected pinned native shape', native, truth)
    assert [l.split('\t')[9:] for l in native['header'] if l.startswith('#CHROM')] == [[truth['track_id']]]
    assert native['commands'] == [dict(stage='FREEBAYES_CALL', argv=['freebayes', '--fasta-reference', 'input/assembly.fasta',
        '--pooled-continuous', '--use-best-n-alleles', '0', '--haplotype-length', '3', '--min-mapping-quality', '20',
        '--min-base-quality', '20', '--min-coverage', '20', '--min-alternate-count', '5', '--min-alternate-fraction', '0.05', 'input/filtered.bam'])]
    summary = single('FREEBAYES_SUMMARY')
    product = run / 'results/products/probe' / (truth['track_id'] + '.caller')
    if truth['expected_negative']:
        assert pipeline_exit != 0
        assert (summary['trace']['status'], summary['trace']['exit'], summary['actual_exitcode']) == ('FAILED', '1', '1'), summary
        assert summary['actual_stderr'] == 'quickalign: ' + truth['diagnostic'] + '\n', summary
        assert not product.exists() and not list((run / 'results/products').rglob('*.caller'))
        assert result['stages']['HTSLIB_CALLED_VARIANTS']['task_absent'] and result['stages']['FREEBAYES_PRODUCTS']['task_absent']
    else:
        assert pipeline_exit == 0 and len(rows) == 5
        for stage in stages:
            task = single(stage)
            assert (task['trace']['status'], task['trace']['exit'], task['actual_exitcode']) == ('COMPLETED', '0', '0'), task
        assert digest(product / 'native.vcf') == native['native_sha256']
        with gzip.open(product / 'alleles.tsv.gz', 'rt') as handle:
            alleles = list(csv.DictReader(handle, delimiter='\t'))
        want = truth['native_records'][0]
        assert len(alleles) == len(want['alts'])
        for i, allele in enumerate(alleles):
            assert (allele['contig'], int(allele['pos']), allele['ref'], allele['alt']) == ('probe', want['pos'], want['ref'], want['alts'][i])
            assert [int(allele[k]) for k in ['dp', 'ro', 'ao', 'alt_forward', 'alt_reverse']] == [want['dp'], want['ro'], want['aos'][i], want['forwards'][i], want['reverses'][i]]
            assert (allele['observed_alt_fraction'], allele['accepted'], allele['reasons'], allele['source_record'], allele['source_alt']) == (truth['accepted_fractions'][i], 'true', '', '1', str(i+1))
        with gzip.open(product / 'accepted.vcf.gz', 'rt') as handle:
            accepted = [l.rstrip('\n').split('\t') for l in handle if not l.startswith('#')]
        assert [v[:7] for v in accepted] == [['probe', str(want['pos']), f'qa1a{i+1}', want['ref'], alt, '.', 'PASS'] for i, alt in enumerate(want['alts'])]
        for i, v in enumerate(accepted):
            info = dict(token.split('=', 1) for token in v[7].split(';'))
            assert info['QA_AF'] == truth['accepted_fractions'][i] and info['QA_RO'] == str(want['ro'])
        analysis = json.loads((product / 'analysis.json').read_text())
        assert analysis['counts'] == dict(native_records=1, native_alts=len(want['alts']), accepted_alts=len(want['alts']))
    data['contract_gate_passed'] = True
    (destination / 'iupac-probe-report.json').write_text(json.dumps(data, indent=2) + '\n')
    print('PASS isolated native ambiguity case:', truth['track_id'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('--strand', type=int, default=0)
    parser.add_argument('--negative', choices=list(NEGATIVES))
    parser.add_argument('--iupac-probe', action='store_true')
    parser.add_argument('--collect-probe-only', action='store_true')
    parser.add_argument('--report-out', type=Path)
    args = parser.parse_args()
    if args.negative:
        negative(args.run, args.negative)
    elif args.iupac_probe or args.collect_probe_only:
        probe_report(args.run, validate=not args.collect_probe_only, output=args.report_out)
    else:
        check(args.run, args.strand)
