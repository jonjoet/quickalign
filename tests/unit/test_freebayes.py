"""Handwritten native records; observation truths are independent of the converter."""
import gzip
import json
from pathlib import Path

import pytest

from qa_common import ValidationError
from qa_freebayes import (DERIVED_KEYS, FREEBAYES_IMAGE, HTSLIB_IMAGE, SAMTOOLS_IMAGE,
    UTILS_IMAGE, package, sha256, summarize, validate_policy)


POLICY = dict(min_mapping_quality=20, min_base_quality=20, exclude_flags=1796,
    use_best_n_alleles=0, haplotype_length=3, min_depth=20, min_alt_count=5, min_alt_strand=0,
    mode='pooled-continuous', min_alt_fraction='0.05', coverage_limit=None,
    overlap_policy='freebayes_native', read_group_policy='track_id')
DERIVED = {key: POLICY[key] for key in DERIVED_KEYS}
HEADER = '''##fileformat=VCFv4.2
##contig=<ID=chr:1,length=100>
##contig=<ID=second,length=20>
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth, including unreported alleles">
##FORMAT=<ID=RO,Number=1,Type=Integer,Description="Reference observations">
##FORMAT=<ID=AO,Number=A,Type=Integer,Description="ALT observations">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Native genotype">
##INFO=<ID=SAF,Number=A,Type=Integer,Description="Forward">
##INFO=<ID=SAR,Number=A,Type=Integer,Description="Reverse">
##INFO=<ID=AF,Number=A,Type=Float,Description="Native AF is not observed AO/DP">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsafe-track
'''


def record(*, chrom='chr:1', pos=10, ref='A', alts='C', qual='0', filt='PASS',
           info='SAF=3;SAR=2;AF=0.99', fmt='GT:DP:RO:AO', sample='0/0:100:20:5'):
    return '\t'.join(map(str, [chrom, pos, '.', ref, alts, qual, filt, info, fmt, sample])) + '\n'


def derive(tmp_path, records='', *, header=HEADER, stderr='', policy=None, sample='safe-track', fasta=None):
    (tmp_path / 'assembly.fasta').write_text(fasta if fasta is not None else '>chr:1\n' + 'A' * 100 + '\n>second\n' + 'C' * 20 + '\n')
    (tmp_path / 'native.vcf').write_text(header + records)
    (tmp_path / 'native.stderr.log').write_text(stderr)
    before = sha256(tmp_path / 'native.vcf')
    try:
        counts = summarize(tmp_path / 'native.vcf', tmp_path / 'native.stderr.log', tmp_path / 'assembly.fasta',
            sample, DERIVED if policy is None else policy, tmp_path / 'derived')
    finally:
        assert sha256(tmp_path / 'native.vcf') == before
    with gzip.open(tmp_path / 'derived/alleles.tsv.gz', 'rt') as handle:
        lines = [line.rstrip('\n').split('\t') for line in handle]
    rows = [dict(zip(lines[0], row)) for row in lines[1:]]
    accepted = [line.split('\t') for line in (tmp_path / 'derived/accepted.vcf').read_text().splitlines() if not line.startswith('#')]
    return counts, rows, accepted


def test_unreported_observations_and_context_are_not_denominator_or_confidence(tmp_path):
    counts, rows, accepted = derive(tmp_path, record())
    assert counts == {'native_records': 1, 'native_alts': 1, 'accepted_alts': 1}
    assert rows[0]['observed_alt_fraction'] == '0.05'
    assert rows[0]['site_qual'] == '0'  # Zero site QUAL and native GT=0/0 do not reject the ALT.
    assert rows[0]['accepted'] == 'true'
    assert accepted[0][2:7] == ['qa1a1', 'A', 'C', '.', 'PASS']
    assert 'QA_AF=0.05' in accepted[0][7]
    assert 'QA_RO=20' in accepted[0][7]
    assert len(accepted[0]) == 8


@pytest.mark.parametrize('ro,aos,forwards,reverses,expected', [
    (40, '20,20,20', '10,10,10', '10,10,10', ['0.2', '0.2', '0.2']),
    (0, '40,30,30', '20,15,15', '20,15,15', ['0.4', '0.3', '0.3']),
])
def test_ref_plus_three_alt_and_three_nonref(tmp_path, ro, aos, forwards, reverses, expected):
    counts, rows, accepted = derive(tmp_path, record(alts='C,G,T', info=f'SAF={forwards};SAR={reverses};AF=0,0,0', sample=f'./.:100:{ro}:{aos}'))
    assert counts['accepted_alts'] == 3
    assert [r['observed_alt_fraction'] for r in rows] == expected
    assert [r[2] for r in accepted] == ['qa1a1', 'qa1a2', 'qa1a3']


@pytest.mark.parametrize('ref,alts', [('A', 'AT'), ('AA', 'A'), ('AA', 'CC'), ('AAA', 'CT'), ('AA', 'AC,CC')])
def test_complex_and_nonparsimonious_identity(tmp_path, ref, alts):
    n = len(alts.split(','))
    counts, rows, accepted = derive(tmp_path, record(ref=ref, alts=alts, qual='.',
        info='SAF=' + ','.join(['3'] * n) + ';SAR=' + ','.join(['2'] * n), sample='0/1:100:20:' + ','.join(['5'] * n)))
    assert counts['accepted_alts'] == n
    assert [r[3:5] for r in accepted] == [[ref, alt] for alt in alts.split(',')]
    assert all('QA_SITE_QUAL' not in r[7] for r in accepted)
    assert [r['source_alt'] for r in rows] == [str(i) for i in range(1, n + 1)]


@pytest.mark.parametrize('dp,ao,fraction,passes', [(100, 7, '0.07', True), (20, 1, '0.05', True), (21, 1, '0.05', False),
    (3, 1, '0.333333333333', True), (1000000000001, 1, '0.000000000001', False),
    (1000000000000, 1, '0.000000000001', True)])
def test_exact_fraction_cutoffs(tmp_path, dp, ao, fraction, passes):
    _, rows, _ = derive(tmp_path, record(info=f'SAF={ao};SAR=0', sample=f'0/1:{dp}:0:{ao}'),
        policy=dict(DERIVED, min_depth=1, min_alt_count=1, min_alt_fraction=fraction))
    assert rows[0]['accepted'] == str(passes).lower()


def test_zero_alt_with_positive_depth(tmp_path):
    counts, rows, accepted = derive(tmp_path, record(info='SAF=0;SAR=0', sample='./.:100:100:0'))
    assert counts == dict(native_records=1, native_alts=1, accepted_alts=0)
    assert rows[0]['observed_alt_fraction'] == '0'
    assert rows[0]['reasons'] == 'alt_count;alt_fraction'
    assert accepted == []


def test_zero_depth_and_deterministic_reasons(tmp_path):
    _, rows, accepted = derive(tmp_path, record(filt='LowQual', info='SAF=0;SAR=0', sample='./.:0:0:0'),
        policy=dict(DERIVED, min_alt_strand=1))
    assert rows[0]['observed_alt_fraction'] == 'NA'
    assert rows[0]['reasons'] == 'native_filter;depth;alt_count;alt_fraction;alt_strand;zero_depth'
    assert accepted == []


@pytest.mark.parametrize('filt,forward,reverse,reason', [('q10', 3, 2, 'native_filter'),
    ('PASS', 5, 0, 'alt_strand'), ('.', 3, 2, '')])
def test_filter_and_strand_acceptance(tmp_path, filt, forward, reverse, reason):
    _, rows, _ = derive(tmp_path, record(filt=filt, info=f'SAF={forward};SAR={reverse}'), policy=dict(DERIVED, min_alt_strand=1))
    assert rows[0]['reasons'] == reason


def test_valid_header_only_has_expected_sample(tmp_path):
    counts, rows, accepted = derive(tmp_path)
    assert counts == dict(native_records=0, native_alts=0, accepted_alts=0)
    assert rows == accepted == []


@pytest.mark.parametrize('header', [HEADER.replace('safe-track', 'Short reads'),
    HEADER.replace('safe-track', 'safe-track\tother'), HEADER.replace('\tFORMAT\tsafe-track', ''),
    HEADER.replace('Number=A,Type=Integer,Description="ALT', 'Number=1,Type=Integer,Description="ALT'),
    HEADER.replace('Type=Integer,Description="Depth', 'Type=Float,Description="Depth'),
    HEADER.replace('##FORMAT=<ID=RO,Number=1,Type=Integer,Description="Reference observations">\n', ''),
    HEADER.replace('length=100', 'length=99'), HEADER.replace('##fileformat=VCFv4.2\n', '')])
def test_bad_header_fails_even_without_records(tmp_path, header):
    with pytest.raises(ValidationError):
        derive(tmp_path, header=header)


@pytest.mark.parametrize('change,message', [
    (dict(info='SAF=4;SAR=2'), 'SAF\\+SAR differs'),
    (dict(info='SAF=3;SAR=2,0'), 'Number=A cardinality'),
    (dict(info='SAF=3'), 'missing mandatory count field'),
    (dict(info='SAF=3;SAR=2;SAF=3'), 'Duplicate or empty VCF INFO'),
    (dict(info='SAF=-3;SAR=8'), 'Invalid nonnegative integer'),
    (dict(info='SAF=3.0;SAR=2'), 'Invalid nonnegative integer'),
    (dict(sample='0/1:100:20:NaN'), 'Invalid nonnegative integer'),
    (dict(sample='0/1:100:20:-1'), 'Invalid nonnegative integer'),
    (dict(sample='0/1:100:20:5.0'), 'Invalid nonnegative integer'),
    (dict(sample='0/1:100:20:101'), 'Reported observation counts exceed'),
    (dict(sample='0/1:100:101:5'), 'Reported observation counts exceed'),
    (dict(sample='0/1:100:20:5,0'), 'Number=A cardinality'),
    (dict(sample='0/1:100:20'), 'Malformed FORMAT/sample cardinality'),
    (dict(fmt='GT:DP:DP:AO'), 'Malformed FORMAT/sample cardinality'),
    (dict(fmt='GT:DP:AD:AO'), 'missing mandatory count field'),
    (dict(alts='<DEL>'), 'Unsupported VCF allele'),
    (dict(alts='*'), 'Unsupported VCF allele'),
    (dict(alts='A]chr:1:20]'), 'Unsupported VCF allele'),
    (dict(alts='C,C'), 'Duplicate ALT'), (dict(alts='A'), 'ALT equal to REF'),
    (dict(pos=0), 'REF extent outside FASTA'),
    (dict(pos=101), 'REF extent outside FASTA'),
    (dict(pos=100, ref='AA'), 'REF extent outside FASTA'),
    (dict(ref='G'), 'REF sequence mismatch'),  # ALT C differs from REF G.
    (dict(chrom='foreign'), 'contig missing from FASTA/header'),
    (dict(qual='NaN'), 'Invalid VCF site QUAL'),
    (dict(qual='inf'), 'Invalid VCF site QUAL'), (dict(qual='-1'), 'Invalid VCF site QUAL'),
    (dict(alts='C,G', info='SAF=3,3;SAR=2,2;AF=0.3', sample='0/1:100:20:5,5'), 'Number=A cardinality'),
    (dict(filt=''), 'Invalid VCF FILTER'), (dict(qual=' 1'), 'Invalid VCF site QUAL'),
    (dict(filt='PASS;'), 'Invalid VCF FILTER'),
])
def test_malformed_records_fail_closed(tmp_path, change, message):
    with pytest.raises(ValidationError, match=message):
        derive(tmp_path, record(**change))


def test_reported_counts_must_fit_depth_even_when_each_alt_fits(tmp_path):
    # Each AO is 60 <= 100, but two emitted alternatives cannot jointly total 120.
    with pytest.raises(ValidationError, match='Reported observation counts exceed FORMAT/DP'):
        derive(tmp_path, record(alts='C,G', info='SAF=30,30;SAR=30,30', sample='./.:100:0:60,60'))


@pytest.mark.parametrize('records', [record(pos=20) + record(pos=10),
    record(chrom='second', ref='C', alts='A') + record(), record() + '##source=late\n',
    record() + record().rstrip('\n') + '\textra\n'])
def test_order_and_late_headers(tmp_path, records):
    with pytest.raises(ValidationError):
        derive(tmp_path, records)


def test_missing_rg_diagnostic_is_fatal(tmp_path):
    with pytest.raises(ValidationError, match='sample matching read group'):
        derive(tmp_path, stderr='WARNING: could not find sample matching read group RG:x\n')


def test_source_record_ordinals_and_deterministic_gzip(tmp_path):
    counts, rows, accepted = derive(tmp_path, record(pos=10) + record(pos=20, alts='C,G',
        info='SAF=3,3;SAR=2,2', sample='./.:100:20:5,5'))
    assert counts == dict(native_records=2, native_alts=3, accepted_alts=3)
    assert [(r['source_record'], r['source_alt']) for r in rows] == [('1', '1'), ('2', '1'), ('2', '2')]
    assert [r[2] for r in accepted] == ['qa1a1', 'qa2a1', 'qa2a2']
    first = (tmp_path / 'derived/alleles.tsv.gz').read_bytes()
    summarize(tmp_path / 'native.vcf', tmp_path / 'native.stderr.log', tmp_path / 'assembly.fasta',
        'safe-track', DERIVED, tmp_path / 'second-derived')
    assert first == (tmp_path / 'second-derived/alleles.tsv.gz').read_bytes()


@pytest.mark.parametrize('fraction', ['0.0500', '.05', '5e-2', '1.0', '0', '1e-13', 'NaN', True, 0.05, '0.05\n'])
def test_producer_requires_canonical_fraction(tmp_path, fraction):
    with pytest.raises(ValidationError):
        validate_policy(dict(POLICY, min_alt_fraction=fraction))


@pytest.mark.parametrize('fraction', ['0.05', '0.00001', '1', '0.000000000001'])
def test_canonical_fraction_examples(fraction):
    assert validate_policy(dict(POLICY, min_alt_fraction=fraction))


@pytest.mark.parametrize('change', [dict(min_depth=True), dict(min_base_quality=0), dict(min_mapping_quality='20'),
    dict(min_alt_strand=-1), dict(exclude_flags=1796.0), dict(use_best_n_alleles=False),
    dict(mode='pooled-discrete'), dict(coverage_limit=100), dict(overlap_policy='remove'), dict(extra=1)])
def test_strict_policy_types_and_constants(change):
    with pytest.raises(ValidationError):
        validate_policy(dict(POLICY, **change))


def test_missing_policy_key():
    with pytest.raises(ValidationError):
        validate_policy({k: v for k, v in POLICY.items() if k != 'min_depth'})


def packaging_inputs(tmp_path):
    derive(tmp_path, record())
    inputs = tmp_path / 'input'
    inputs.mkdir()
    for name, source in [('native.vcf', tmp_path / 'native.vcf'), ('native.stderr.log', tmp_path / 'native.stderr.log'),
            ('alleles.tsv.gz', tmp_path / 'derived/alleles.tsv.gz'), ('summary.json', tmp_path / 'derived/summary.json')]:
        (inputs / name).symlink_to(source)  # Actual Nextflow staging uses symlinks too.
    (inputs / 'accepted.vcf.gz').write_bytes(b'compressed-vcf-fixture')
    (inputs / 'accepted.vcf.gz.tbi').write_bytes(b'index-fixture')
    provenance = []
    for stage, tools in [('SAMTOOLS_CALLING_INPUT', [('samtools', '1.22.1', SAMTOOLS_IMAGE)]),
        ('FREEBAYES_CALL', [('freebayes', '1.3.10', FREEBAYES_IMAGE)]),
        ('FREEBAYES_SUMMARY', [('python', '3.12.0', UTILS_IMAGE)]),
        ('HTSLIB_CALLED_VARIANTS', [('bgzip', '1.22.1', HTSLIB_IMAGE), ('tabix', '1.22.1', HTSLIB_IMAGE)])]:
        path = tmp_path / (stage + '.json')
        path.write_text(json.dumps({'commands': [{'stage': stage, 'argv': ['tool', 'input/relative']}],
            'tools': [dict(name=n, version=v, image=i) for n, v, i in tools]}))
        provenance.append(path)
    meta = dict(id='ref.safe-track', track_id='safe-track', label=' Sample ID:7', reference='ref',
        technology='nanopore', layout='single', read_names=['reads.fastq'])
    return meta, inputs, provenance


def test_packaging_native_bytes_and_schema(tmp_path):
    meta, inputs, provenance = packaging_inputs(tmp_path)
    data = package(meta, POLICY, inputs, provenance, tmp_path / 'safe-track.caller')
    assert data['counts'] == dict(native_records=1, native_alts=1, accepted_alts=1)
    assert set(data) == {'schema', 'schema_version', 'kind', 'reference_id', 'track_id', 'technology', 'layout',
        'source', 'policy', 'tools', 'commands', 'counts', 'status', 'files'}
    assert data['policy'] == POLICY
    assert data['status'] == 'complete'
    assert [f['path'] for f in data['files']] == ['accepted.vcf.gz', 'accepted.vcf.gz.tbi', 'alleles.tsv.gz', 'native.stderr.log', 'native.vcf']
    assert (tmp_path / 'safe-track.caller/native.vcf').read_bytes() == (tmp_path / 'native.vcf').read_bytes()
    assert all(not p.is_symlink() for p in (tmp_path / 'safe-track.caller').iterdir())


@pytest.mark.parametrize('case,message', [
    ('image', 'differs from approved pin'), ('version', 'differs from approved pin'),
    ('absolute', 'relative argv provenance'), ('option_absolute', 'relative argv provenance'),
    ('traversal', 'relative argv provenance'), ('nested_traversal', 'relative argv provenance'),
    ('option_traversal', 'relative argv provenance'), ('order', 'relative argv provenance'),
    ('extra_meta', 'tmeta has missing or extra keys'), ('missing_meta', 'tmeta has missing or extra keys'),
    ('identity', 'technology/layout/id'), ('layout', 'technology/layout/id'),
    ('unsafe', 'Unsafe caller assignment identity'), ('depth', 'min_depth must be an integer'),
    ('cap', 'coverage_limit must be None'), ('summary', 'Invalid caller summary counts'),
    ('missing_file', 'not a regular file'),
])
def test_packaging_refusals(tmp_path, case, message):
    meta, inputs, provenance = packaging_inputs(tmp_path)
    policy = dict(POLICY)
    caller = json.loads(provenance[1].read_text())
    if case == 'image':
        caller['tools'][0]['image'] = FREEBAYES_IMAGE.split('@')[0]
    elif case == 'version':
        caller['tools'][0]['version'] = '1.3.9'
    elif case in {'absolute', 'option_absolute', 'traversal', 'nested_traversal', 'option_traversal'}:
        bad = {'absolute': '/home/example/filtered.bam',
            'option_absolute': '--bam=/home/example/filtered.bam', 'traversal': '../../filtered.bam',
            'nested_traversal': 'input/../../filtered.bam', 'option_traversal': '--bam=../filtered.bam'}
        caller['commands'][0]['argv'] = ['freebayes', bad[case]]
    elif case == 'order':
        provenance[0], provenance[1] = provenance[1], provenance[0]
    elif case == 'extra_meta':
        meta['display_seed'] = 1
    elif case == 'missing_meta':
        del meta['label']
    elif case == 'identity':
        meta['id'] = 'other.safe-track'
    elif case == 'layout':
        meta['layout'] = 'paired'
    elif case == 'unsafe':
        meta['track_id'] = 'Sample ID:7'
    elif case == 'depth':
        policy['min_depth'] = '20'
    elif case == 'cap':
        policy['coverage_limit'] = 200
    elif case == 'summary':
        (inputs / 'summary.json').write_text(json.dumps(dict(native_records=1, native_alts=1, accepted_alts=2)))
    elif case == 'missing_file':
        (inputs / 'accepted.vcf.gz.tbi').unlink()
    if case in {'image', 'version', 'absolute', 'option_absolute', 'traversal', 'nested_traversal', 'option_traversal'}:
        provenance[1].write_text(json.dumps(caller))
    before = (inputs / 'native.vcf').read_bytes()
    try:
        with pytest.raises(ValidationError, match=message):
            package(meta, policy, inputs, provenance, tmp_path / 'safe-track.caller')
    finally:
        assert (inputs / 'native.vcf').read_bytes() == before


@pytest.mark.parametrize('base', ['U', 'X', '-'])
def test_fasta_alphabet_restriction_is_explicit(tmp_path, base):
    with pytest.raises(ValidationError, match='FASTA contains invalid sequence'):
        derive(tmp_path, fasta='>chr:1\n' + 'A' * 9 + base + 'A' * 90 + '\n>second\n' + 'C' * 20 + '\n')


def test_iupac_spanning_native_ref_fails_without_rewriting(tmp_path):
    fasta = '>chr:1\n' + 'A' * 10 + 'R' + 'A' * 89 + '\n>second\n' + 'C' * 20 + '\n'
    with pytest.raises(ValidationError, match='Unsupported VCF allele'):
        derive(tmp_path, record(ref='AR'), fasta=fasta)
    assert (tmp_path / 'native.vcf').read_text() == HEADER + record(ref='AR')


@pytest.mark.parametrize('case,ref,alt,window,info,sample,expected', [
    ('U1', 'N', 'A', 'R', 'SAF=50;SAR=50', './.:100:0:100', 'hint'),
    ('U2', 'CN', 'TA,CA', 'CR', 'SAF=10,40;SAR=10,40', './.:100:0:20,80', 'hint'),
    ('U3', 'N', 'A', 'N', 'SAF=50;SAR=50', './.:100:0:100', '1'),
    ('U4', 'CN', 'TA,CA', 'CN', 'SAF=10,40;SAR=10,40', './.:100:0:20,80', '0.2,0.8'),
    ('U5', 'G', 'C', 'A', 'SAF=3;SAR=2', './.:100:20:5', 'generic'),
    ('U6', 'GN', 'TA', 'CR', 'SAF=3;SAR=2', './.:100:20:5', 'generic'),
    ('U7', 'AR', 'A', 'AR', 'SAF=3;SAR=2', './.:100:20:5', 'alphabet'),
    ('U8', 'AA', 'C', 'A', 'SAF=3;SAR=2', './.:100:20:5', 'extent'),
    ('U9', 'G' + 'A' * 4999, 'C', 'A' * 5000, 'SAF=3;SAR=2', './.:100:20:5', 'bounded'),
])
def test_ruling_handwritten_ref_cases(tmp_path, case, ref, alt, window, info, sample, expected):
    # Expectations are handwritten from the ruling, not native execution or the converter.
    length = max(100, 9 + len(window))
    sequence = 'A' * 9 + window + 'A' * (length - 9 - len(window))
    pos = length if expected == 'extent' else 10
    header = HEADER.replace('length=100', f'length={length}')
    fasta = '>chr:1\n' + sequence + '\n>second\n' + 'C' * 20 + '\n'
    native_bytes = (header + record(pos=pos, ref=ref, alts=alt, info=info, sample=sample)).encode()
    if expected in {'1', '0.2,0.8'}:
        counts, rows, accepted = derive(tmp_path, record(pos=pos, ref=ref, alts=alt, info=info, sample=sample), header=header, fasta=fasta)
        assert counts == dict(native_records=1, native_alts=len(alt.split(',')), accepted_alts=len(alt.split(',')))
        assert [r['observed_alt_fraction'] for r in rows] == expected.split(',')
        assert all(r['ro'] == '0' and r['accepted'] == 'true' for r in rows)
        assert [r[3:5] for r in accepted] == [[ref, a] for a in alt.split(',')]
    else:
        message = 'Unsupported VCF allele' if expected == 'alphabet' else (
            'VCF REF extent outside FASTA' if expected == 'extent' else 'VCF REF sequence mismatch')
        with pytest.raises(ValidationError, match=message) as caught:
            derive(tmp_path, record(pos=pos, ref=ref, alts=alt, info=info, sample=sample), header=header, fasta=fasta)
        diagnostic = str(caught.value)
        assert '\n' not in diagnostic and '\r' not in diagnostic and len(diagnostic) < 400
        assert str(tmp_path) not in diagnostic
        if expected != 'alphabet':
            assert 'record 1' in diagnostic and "contig 'chr:1'" in diagnostic
            assert f'POS {pos}' in diagnostic and f'REF length {len(ref)}' in diagnostic
            assert 'native REF' in diagnostic and 'FASTA' in diagnostic
        assert ('native N opposite non-ACGTN FASTA ambiguity' in diagnostic) == (expected == 'hint')
        if expected in {'hint', 'generic'}:
            assert repr(ref) in diagnostic and repr(window) in diagnostic
        if expected == 'bounded':
            assert diagnostic.count('(truncated)') == 2
            assert repr(ref[:40]) in diagnostic and repr(window[:40]) in diagnostic
    assert (tmp_path / 'native.vcf').read_bytes() == native_bytes
