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


def derive(tmp_path, records='', *, header=HEADER, stderr='', policy=None, sample='safe-track'):
    (tmp_path / 'assembly.fasta').write_text('>chr:1\n' + 'A' * 100 + '\n>second\n' + 'C' * 20 + '\n')
    (tmp_path / 'native.vcf').write_text(header + records)
    (tmp_path / 'native.stderr.log').write_text(stderr)
    before = sha256(tmp_path / 'native.vcf')
    counts = summarize(tmp_path / 'native.vcf', tmp_path / 'native.stderr.log', tmp_path / 'assembly.fasta',
        sample, DERIVED if policy is None else policy, tmp_path / 'derived')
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


@pytest.mark.parametrize('dp,ao,fraction,passes', [(20, 1, '0.05', True), (21, 1, '0.05', False),
    (3, 1, '0.333333333333', True), (1000000000001, 1, '0.000000000001', False),
    (1000000000000, 1, '0.000000000001', True)])
def test_exact_fraction_cutoffs(tmp_path, dp, ao, fraction, passes):
    _, rows, _ = derive(tmp_path, record(info=f'SAF={ao};SAR=0', sample=f'0/1:{dp}:0:{ao}'),
        policy=dict(DERIVED, min_depth=1, min_alt_count=1, min_alt_fraction=fraction))
    assert rows[0]['accepted'] == str(passes).lower()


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


@pytest.mark.parametrize('change', [
    dict(info='SAF=4;SAR=2'), dict(info='SAF=3;SAR=2,0'), dict(info='SAF=3'),
    dict(info='SAF=3;SAR=2;SAF=3'), dict(info='SAF=-3;SAR=8'), dict(info='SAF=3.0;SAR=2'),
    dict(sample='0/1:100:20:NaN'), dict(sample='0/1:100:20:-1'), dict(sample='0/1:100:20:5.0'),
    dict(sample='0/1:100:20:101'), dict(sample='0/1:100:101:5'), dict(sample='0/1:100:20:5,0'),
    dict(sample='0/1:100:20'), dict(fmt='GT:DP:DP:AO'), dict(fmt='GT:DP:AD:AO'),
    dict(alts='<DEL>'), dict(alts='*'), dict(alts='A]chr:1:20]'), dict(alts='C,C'), dict(alts='A'),
    dict(pos=0), dict(pos=101), dict(pos=100, ref='AA'), dict(ref='C'), dict(chrom='foreign'),
    dict(qual='NaN'), dict(qual='inf'), dict(qual='-1'), dict(alts='C,G', info='SAF=3,3;SAR=2,2;AF=0.3', sample='0/1:100:20:5,5'),
    dict(filt=''), dict(qual=' 1'), dict(filt='PASS;'),
])
def test_malformed_records_fail_closed(tmp_path, change):
    with pytest.raises(ValidationError):
        derive(tmp_path, record(**change))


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


def test_packaging_native_bytes_and_schema(tmp_path):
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
    data = package(meta, POLICY, inputs, provenance, tmp_path / 'safe-track.caller')
    assert data['counts'] == dict(native_records=1, native_alts=1, accepted_alts=1)
    assert set(data) == {'schema', 'schema_version', 'kind', 'reference_id', 'track_id', 'technology', 'layout',
        'source', 'policy', 'tools', 'commands', 'counts', 'status', 'files'}
    assert data['policy'] == POLICY
    assert data['status'] == 'complete'
    assert [f['path'] for f in data['files']] == ['accepted.vcf.gz', 'accepted.vcf.gz.tbi', 'alleles.tsv.gz', 'native.stderr.log', 'native.vcf']
    assert (tmp_path / 'safe-track.caller/native.vcf').read_bytes() == (tmp_path / 'native.vcf').read_bytes()
    assert all(not p.is_symlink() for p in (tmp_path / 'safe-track.caller').iterdir())
