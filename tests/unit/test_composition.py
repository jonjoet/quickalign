"""Independent handwritten grammar/count oracles; no parser-generated truth."""
import gzip
import json

import pytest

from qa_common import ValidationError
from qa_composition import (POLICY, COLUMNS, Reference, observation_counts, summarize, validate_policy,
                            package, SAMTOOLS_IMAGE, HTSLIB_IMAGE, UCSC_IMAGE, UTILS_IMAGE)


@pytest.mark.parametrize('bases,qualities,depth,ref,expected', [
    (b'.,AaCcGgTtNn*#><', b'I' * 16, 16, b'A', [2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    (b'.,RrYy', b'I' * 6, 6, b'R', [0, 0, 0, 0, 0, 0, 0, 0, 3, 3, 0, 0, 0, 0]),
    (b'^F.+12ACGTACGTACGT$,-11acgtacgtacg', b'II', 2, b'G', [0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0]),
    (b'.+10ACGT*#ACGT-10ACGTACGTAC', b'I', 1, b'C', [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
    (b'.+1=', b'I', 1, b'A', [1, 0] + [0] * 12),
    (b'*', b'*', 0, b'A', [0] * 14),
    (b'*', b'*', 1, b'A', [0] * 10 + [1, 0, 0, 0]),
])
def test_handwritten_observation_counts(bases, qualities, depth, ref, expected):
    assert observation_counts(bases, qualities, depth, ref) == expected


@pytest.mark.parametrize('bases,quality,depth', [
    (b'', b'', 0), (b'*', b'', 0), (b'', b'*', 0), (b'**', b'*', 0),
    (b'A', b'II', 1), (b'AA', b'I', 1), (b'A', b'I', 2), (b'?', b'I', 1),
    (b'^', b'I', 1), (b'^F', b'I', 1), (b'^FA^F', b'II', 2), (b'^\x01A', b'I', 1),
    (b'$A', b'I', 1), (b'A$$', b'I', 1), (b'+1AA', b'I', 1), (b'A$+1A', b'I', 1),
    (b'A+0', b'I', 1), (b'A+01A', b'I', 1), (b'A+12AC', b'I', 1),
    (b'A-10ACGTACGT?A', b'I', 1), (b'A+1A+1A', b'I', 1), (b'A', b'\x7f', 1),
    (b'A', b' ', 1), (b'A', b'I', -1),
])
def test_malformed_grammar_fails(bases, quality, depth):
    with pytest.raises(ValidationError):
        observation_counts(bases, quality, depth, b'A')


def test_exact_12000_four_bases_no_cap():
    # Independent literal counts, deliberately above mpileup's default 8000.
    assert observation_counts(b'A' * 3000 + b'c' * 3000 + b'G' * 3000 + b't' * 3000,
                              b'I' * 12000, 12000, b'A', 20) == [3000, 0, 0, 3000, 3000, 0, 0, 3000, 0, 0, 0, 0, 0, 0]


def test_q9_deletion_is_not_zero_depth():
    assert observation_counts(b'*', b'*', 1, b'A', 9)[10] == 1
    with pytest.raises(ValidationError, match='quality'):
        observation_counts(b'*', b'*', 1, b'A', 10)
    assert observation_counts(b'*', b'*', 0, b'A', 20) == [0] * 14


def reference(tmp_path):
    fasta = tmp_path / 'assembly.fasta'
    fasta.write_bytes(b'>z:alt\naR\n>a\nC\n')
    fai = tmp_path / 'assembly.fasta.fai'
    fai.write_text('z:alt\t2\t7\t2\t3\na\t1\t13\t1\t2\n')
    return fasta, fai


def test_full_table_softmask_ambiguity_gaps_and_rle(tmp_path):
    fasta, fai = reference(tmp_path)
    source = tmp_path / 'x.gz'
    source.write_bytes(gzip.compress(b'z:alt\t1\ta\t4\t.,Cc\tIIII\nz:alt\t2\tr\t1\t.\tI\na\t1\tC\t0\t*\t*\n'))
    out = tmp_path / 'out'
    result = summarize(source, fasta, fai, POLICY.copy(), out)
    assert result['counts'] == dict(reference_positions=3, acgt_positions=1, pileup_observations=5, acgt_observations=4)
    assert result['fraction_status'] == 'available'
    rows = (out / 'counts.tsv').read_text().splitlines()
    assert rows[0] == '#' + '\t'.join(COLUMNS)
    assert rows[1] == 'z:alt\t1\tA\t4\t4\t1\t1\t1\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0'
    assert (out / 'A.bedgraph').read_text() == 'z:alt\t0\t1\t0.5\n'
    assert (out / 'T.bedgraph').read_text() == 'z:alt\t0\t1\t0\n'
    assert (out / 'depth.bedgraph').read_text() == 'z:alt\t0\t1\t4\nz:alt\t1\t2\t0\na\t0\t1\t0\n'


@pytest.mark.parametrize('text', [
    b'', b'z:alt\t1\tA\t0\t*\t*',
    b'z:alt\t1\tA\t0\t\t\n', b'z:alt\t0\tA\t0\t*\t*\n',
    b'z:alt\t1\tC\t0\t*\t*\n', b'z:alt\t2\tR\t0\t*\t*\n',
    b'unknown\t1\tA\t0\t*\t*\n',
    b'z:alt\t1\tA\t0\t*\t*\nz:alt\t1\tA\t0\t*\t*\n',
    b'z:alt\t1\tA\t0\t*\t*\nz:alt\t2\tR\t0\t*\t*\na\t1\tC\t0\t*\t*\na\t2\tC\t0\t*\t*\n',
])
def test_position_and_field_errors_fail_closed(tmp_path, text):
    fasta, fai = reference(tmp_path)
    source = tmp_path / 'x.gz'
    source.write_bytes(gzip.compress(text))
    with pytest.raises(ValidationError):
        summarize(source, fasta, fai, POLICY.copy(), tmp_path / 'out')


def test_corrupt_gzip_fails(tmp_path):
    fasta, fai = reference(tmp_path)
    source = tmp_path / 'x.gz'
    source.write_bytes(gzip.compress(b'z:alt\t1\tA\t0\t*\t*\n')[:-5])
    with pytest.raises(ValidationError):
        summarize(source, fasta, fai, POLICY.copy(), tmp_path / 'out')


def test_no_usable_bases_has_only_zero_depth_data(tmp_path):
    fasta, fai = reference(tmp_path)
    source = tmp_path / 'x.gz'
    source.write_bytes(gzip.compress(b'z:alt\t1\tA\t0\t*\t*\nz:alt\t2\tR\t0\t*\t*\na\t1\tC\t0\t*\t*\n'))
    summary = summarize(source, fasta, fai, POLICY.copy(), tmp_path / 'out')
    assert summary['fraction_status'] == 'no_usable_bases'
    assert all((tmp_path / 'out' / f'{b}.bedgraph').stat().st_size == 0 for b in 'ACGT')
    assert (tmp_path / 'out' / 'depth.bedgraph').read_text() == 'z:alt\t0\t2\t0\na\t0\t1\t0\n'


@pytest.mark.parametrize('key,value', [
    ('min_mapping_quality', True), ('min_base_quality', '20'), ('min_base_quality', 0),
    ('min_mapping_quality', 256), ('min_base_quality', 94), ('exclude_flags', 3844),
    ('max_depth_argument', 8000), ('reverse_del', 1), ('baq', True),
    ('overlap_policy', 'none'), ('positions', 'covered_only'),
    ('fraction_denominator', 'pileup_depth'), ('overlap_removal', True),
])
def test_policy_types_keys_constants_fail(key, value):
    policy = POLICY | {key: value}
    with pytest.raises(ValidationError):
        validate_policy(policy)


def test_policy_missing_key_and_normalized_boundary():
    assert validate_policy(POLICY.copy()) == POLICY
    with pytest.raises(ValidationError):
        validate_policy({k: v for k, v in POLICY.items() if k != 'baq'})


def test_reference_chunk_cache_wraps_lines_and_64k_boundary(tmp_path):
    sequence = (b'AcgTRn' * 11000)[:65540]
    fasta = tmp_path / 'reference.fasta'
    fasta.write_bytes(b'>wrap\n' + b''.join(sequence[i:i + 60] + b'\n' for i in range(0, len(sequence), 60)))
    fai = tmp_path / 'reference.fasta.fai'
    fai.write_text('wrap\t65540\t6\t60\t61\n')
    ref = Reference(fasta, fai)
    try:
        for pos in (1, 60, 61, 65535, 65536, 65537, 65540):
            assert ref.base(0, pos) == sequence[pos - 1:pos].upper()
            assert len(ref.cache) <= 65536
    finally:
        ref.close()


@pytest.mark.parametrize('letter', ['U', 'X', '-'])
def test_non_dna_iupac_reference_is_refused(tmp_path, letter):
    fasta = tmp_path / 'reference.fasta'
    fasta.write_text('>ref\n' + letter + '\n')
    fai = tmp_path / 'reference.fasta.fai'
    fai.write_text('ref\t1\t5\t1\t2\n')
    reference = Reference(fasta, fai)
    try:
        with pytest.raises(ValidationError, match='FASTA/FAI'):
            reference.base(0, 1)
    finally:
        reference.close()


@pytest.fixture
def packaging(tmp_path):
    staged = tmp_path / 'staged'
    staged.mkdir()
    for name in ['counts.tsv.gz', 'counts.tsv.gz.tbi', 'depth.bw', *[base + '.bw' for base in 'ACGT']]:
        (staged / name).write_bytes(b'packaging-test:' + name.encode())
    def tool(name, version, image):
        return dict(name=name, version=version, image=image)
    # Literal positive provenance, independently supplied to the package boundary.
    records = [
        dict(stage='SAMTOOLS_COMPOSITION_PILEUP', commands=[
            ['samtools', 'mpileup', '-aa', '-A', '-B', '-d', '0', '-q', '20', '-Q', '20', '--ff', '1796', '--reverse-del', '-f', 'input/assembly.fasta', 'input/reads.bam'],
            ['gzip', '-1n']], tools=[tool('samtools', '1.22.1', SAMTOOLS_IMAGE), tool('gzip', 'BusyBox 1.36.1', SAMTOOLS_IMAGE)]),
        dict(stage='COMPOSITION_SUMMARY', commands=[['qa_composition.py', 'summary']], tools=[tool('python', '3.12.12', UTILS_IMAGE)]),
        dict(stage='HTSLIB_COMPOSITION_COUNTS', commands=[['bgzip', '-c', 'input/counts.tsv'], ['tabix', '-s', '1', '-b', '2', '-e', '2', 'counts.tsv.gz']],
             tools=[tool('bgzip', '1.22.1', HTSLIB_IMAGE), tool('tabix', '1.22.1', HTSLIB_IMAGE)]),
        dict(stage='UCSC_COMPOSITION_BIGWIG', commands=[['env', 'LC_ALL=C', 'sort', '-k1,1', '-k2,2n', 'input/depth.bedgraph'], ['bedGraphToBigWig', 'depth.sorted.bedgraph', 'chrom.sizes', 'depth.bw']],
             tools=[tool('ucsc-bedgraphtobigwig', '482', UCSC_IMAGE)]),
        dict(stage='COMPOSITION_PRODUCTS', commands=[['qa_composition.py', 'products']], tools=[tool('python', '3.12.12', UTILS_IMAGE)])]
    return dict(staged=staged, summary=dict(fraction_status='available', counts=dict(reference_positions=2, acgt_positions=1, pileup_observations=4, acgt_observations=3)),
                summary_path=tmp_path / 'summary.json', records=records,
                provenance=[tmp_path / f'stage-{i}.json' for i in range(5)], policy=POLICY.copy(),
                identity=dict(reference_id='ref', track_id='track', technology='illumina', layout='single'), out=tmp_path / 'product')


def package_fixture(state):
    state['summary_path'].write_text(json.dumps(state['summary']))
    for path, record in zip(state['provenance'], state['records']):
        path.write_text(json.dumps(record))
    return package(state['staged'], state['summary_path'], state['policy'], state['identity'], state['provenance'], state['out'])


@pytest.mark.parametrize('available', [True, False])
def test_package_fixed_files_metadata_and_regular_copies(packaging, available):
    if not available:
        for base in 'ACGT':
            (packaging['staged'] / (base + '.bw')).unlink()
        packaging['summary'] = dict(fraction_status='no_usable_bases', counts=dict(reference_positions=2, acgt_positions=0, pileup_observations=0, acgt_observations=0))
    metadata = package_fixture(packaging)
    assert set(metadata) == {'schema', 'schema_version', 'kind', 'reference_id', 'track_id', 'technology', 'layout', 'source', 'policy', 'tools', 'commands', 'counts', 'status', 'files', 'fraction_status'}
    assert metadata['schema'] == 'quickalign-mixed-product' and metadata['schema_version'] == 1 and metadata['kind'] == 'composition'
    assert metadata['policy'] == POLICY and metadata['counts'] == packaging['summary']['counts']
    assert {p.name for p in packaging['out'].iterdir()} == {p.name for p in packaging['staged'].iterdir()} | {'analysis.json'}
    assert all(not p.is_symlink() and p.is_file() for p in packaging['out'].iterdir())
    for record in metadata['files']:
        assert (packaging['out'] / record['path']).read_bytes() == (packaging['staged'] / record['path']).read_bytes()


@pytest.mark.parametrize('case', ['missing_file', 'extra_file', 'empty_file', 'directory_file',
    'wrong_pin', 'wrong_version', 'missing_tool', 'unknown_tool', 'bad_tool_fields', 'conflicting_version',
    'unknown_stage', 'duplicate_stage', 'bad_stage_fields', 'argv_string', 'argv_nonstring', 'argv_absolute', 'argv_empty', 'argv_nul', 'commands_string', 'tools_string',
    'capped_depth', 'wrong_bq', 'wrong_mq', 'wrong_flags', 'wrong_gzip',
    'identity_extra', 'identity_unsafe', 'identity_type', 'technology', 'layout', 'nanopore_paired',
    'count_bool', 'count_negative', 'count_missing', 'count_acgt_exceeds', 'count_positions_exceed', 'fraction_status', 'fraction_count_contradiction'])
def test_package_rejects_contract_contradictions(packaging, case):
    records = packaging['records']
    counts = packaging['summary']['counts']
    if case == 'missing_file': (packaging['staged'] / 'depth.bw').unlink()
    elif case == 'extra_file': (packaging['staged'] / 'unexpected.bw').write_bytes(b'x')
    elif case == 'empty_file': (packaging['staged'] / 'depth.bw').write_bytes(b'')
    elif case == 'directory_file':
        (packaging['staged'] / 'depth.bw').unlink()
        (packaging['staged'] / 'depth.bw').mkdir()
    elif case == 'wrong_pin': records[0]['tools'][0]['image'] = 'samtools:unapproved'
    elif case == 'wrong_version': records[0]['tools'][0]['version'] = '1.23'
    elif case == 'missing_tool': records[0]['tools'].pop()
    elif case == 'unknown_tool': records[0]['tools'][0]['name'] = 'another-tool'
    elif case == 'bad_tool_fields': records[0]['tools'][0]['extra'] = 'unknown'
    elif case == 'conflicting_version': records[-1]['tools'][0]['version'] = '3.99'
    elif case == 'unknown_stage': records[0]['stage'] = 'UNKNOWN_STAGE'
    elif case == 'duplicate_stage': records[1]['stage'] = records[0]['stage']
    elif case == 'bad_stage_fields': records[0]['extra'] = 'unknown'
    elif case == 'argv_string': records[1]['commands'][0] = 'qa_composition.py'
    elif case == 'argv_nonstring': records[1]['commands'][0].append(1)
    elif case == 'argv_absolute': records[1]['commands'][0].append('/host/input')
    elif case == 'argv_empty': records[1]['commands'][0] = []
    elif case == 'argv_nul': records[1]['commands'][0].append('input\x00name')
    elif case == 'commands_string': records[1]['commands'] = 'qa_composition.py'
    elif case == 'tools_string': records[1]['tools'] = 'python'
    elif case in ('capped_depth', 'wrong_bq', 'wrong_mq', 'wrong_flags'):
        flag, value = {'capped_depth': ('-d', '8000'), 'wrong_bq': ('-Q', '13'), 'wrong_mq': ('-q', '19'), 'wrong_flags': ('--ff', '3844')}[case]
        argv = records[0]['commands'][0]
        argv[argv.index(flag) + 1] = value
    elif case == 'wrong_gzip': records[0]['commands'][1] = ['gzip', '-1']
    elif case == 'identity_extra': packaging['identity']['extra'] = 'unknown'
    elif case == 'identity_unsafe': packaging['identity']['track_id'] = '../track'
    elif case == 'identity_type': packaging['identity']['reference_id'] = True
    elif case == 'technology': packaging['identity']['technology'] = 'unknown'
    elif case == 'layout': packaging['identity']['layout'] = 'unknown'
    elif case == 'nanopore_paired': packaging['identity'].update(technology='nanopore', layout='paired')
    elif case == 'count_bool': counts['acgt_positions'] = True
    elif case == 'count_negative': counts['pileup_observations'] = -1
    elif case == 'count_missing': del counts['acgt_positions']
    elif case == 'count_acgt_exceeds': counts['acgt_observations'] = 5
    elif case == 'count_positions_exceed': counts['acgt_positions'] = 3
    elif case == 'fraction_status': packaging['summary']['fraction_status'] = 'unknown'
    elif case == 'fraction_count_contradiction': counts.update(acgt_positions=0, acgt_observations=0)
    else: raise AssertionError(case)
    with pytest.raises(ValidationError):
        package_fixture(packaging)
