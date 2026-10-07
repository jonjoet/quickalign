from pathlib import Path
import pytest
from qa_common import ValidationError
from qa_display_skipped import skipped


def test_skipped_tie_order_and_zero(tmp_path):
    counts = tmp_path / 'counts.tsv'
    counts.write_text('z:part\t0\t100\t30\na\t0\t50\t30\n')
    skipped(counts, 'track', [10, 20], 40, 7, tmp_path / 'out')
    for target in (10, 20):
        fields = dict(line.split('\t') for line in (tmp_path / 'out' / f'track.{target}.level.tsv').read_text().splitlines())
        assert fields == dict(track_id='track', status='skipped', target=str(target), ceiling='40', seed='7',
                              source_contig='z:part', source_start='0', source_end='100', source_count='30')
    counts.write_text('a\t0\t50\t0\n')
    skipped(counts, 'track', [10], 40, 7, tmp_path / 'zero')
    assert 'source_count\t0' in (tmp_path / 'zero/track.10.level.tsv').read_text()


@pytest.mark.parametrize('text,message', [('', 'nonempty'), ('a\t0\t1\t-1\n','Malformed'),
    ('a\t0\t0\t2\n','extent'), ('a\t0\t1\t2\na\t0\t2\t3\n','Duplicate'),
    ('a\t0\t1\t2\nb\t0\t1\t2\na\t1\t2\t2\n','contig'), ('a\t0\t1\t2\textra','Malformed')])
def test_bad_counts(tmp_path, text, message):
    counts = tmp_path / 'counts'; counts.write_text(text)
    with pytest.raises(ValidationError, match=message):
        skipped(counts, 'x', [1], 2, 0, tmp_path / 'out')
    assert not (tmp_path / 'out').exists()


@pytest.mark.parametrize('targets,ceiling,seed', [([], 10, 0), ([1,1],10,0), ([10],10,0), ([0],10,0), ([1],10,-1)])
def test_bad_policy(tmp_path, targets, ceiling, seed):
    with pytest.raises(ValidationError, match='policy'):
        skipped(tmp_path / 'absent', 'x', targets, ceiling, seed, tmp_path / 'out')
