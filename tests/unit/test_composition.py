"""Independent handwritten grammar/count oracles; no parser-generated truth."""
import gzip

import pytest

from qa_common import ValidationError
from qa_composition import POLICY, COLUMNS, Reference, observation_counts, summarize, validate_policy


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
