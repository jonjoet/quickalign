#!/usr/bin/env python3
"""Independent SAM/count oracles and validated immutable dense-input exchange."""
import argparse
import hashlib
import json
from pathlib import Path
import re


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def write(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2) + '\n')


def qname_survivor(name):
    """Independent uint32 X31 then Wang, htslib 1.22.1 khash.h/sam.c.

    Bit 1 retains first encountered alignment a (forward in these literal SAMs);
    bit 0 retains second b (reverse). All arithmetic wraps at 32 bits.
    """
    mask = 0xffffffff
    value = 0
    for byte in name.encode('ascii'):
        value = (31 * value + byte) & mask
    value = (value + (~(value << 15) & mask)) & mask
    value ^= value >> 10
    value = (value + (value << 3)) & mask
    value ^= value >> 6
    value = (value + (~(value << 11) & mask)) & mask
    value ^= value >> 16
    return value & 1


def meta(track, layout='single', technology='illumina'):
    return dict(id='ref.' + track, track_id=track, label=track, technology=technology,
                layout=layout, read_names=['reads.fastq'], reference='ref')


def make_fixture(out):
    out.mkdir(parents=True, exist_ok=True)
    contigs = [('z:part', 160), ('a-empty', 3), ('long', 32768)]
    sequences = [('z:part', 'a' * 89 + 'RN' + 'a' * 69), ('a-empty', 'AAA'), ('long', 'A' * 32768)]
    fasta = out / 'assembly.fasta'
    fasta.write_text(''.join(f'>{name}\n{sequence}\n' for name, sequence in sequences))
    # Every expected integer below is constructed from fixture design, never pileup/parser output.
    expected = {(name, pos): [0] * 14 for name, length in contigs for pos in range(1, length + 1)}
    records = []
    def add(name, flag, chrom, pos, cigar, seq, quality, mq=60, mate='*', mpos=0, tlen=0):
        qualities = chr(33 + quality) * len(seq) if type(quality) is int else quality
        records.append('\t'.join(map(str, [name, flag, chrom, pos, mq, cigar, mate, mpos, tlen, seq, qualities])) + '\tRG:Z:mixture\n')
    def count(chrom, pos, base, strand=0, number=1):
        expected[chrom, pos][2 * ['A', 'C', 'G', 'T', 'N', 'DEL', 'SKIP'].index(base) + strand] += number
    # Exactly 12000 passing observations, all four bases and both strands.
    for base in 'ACGT':
        for strand in (0, 1):
            for i in range(1500):
                add(f'dense_{base}_{strand}_{i}', 16 * strand, 'z:part', 1, '1M', base, 40)
            count('z:part', 1, base, strand, 1500)
    # Three-base locus below calling min_depth, retains uncalled alternative observations.
    for base, number in [('A', 1), ('C', 2), ('G', 3)]:
        for strand in (0, 1):
            for i in range(number):
                add(f'three_{base}_{strand}_{i}', 16 * strand, 'z:part', 2, '1M', base, 40)
            count('z:part', 2, base, strand, number)
    overlap_oracles = []
    def pair(name, pos, left, right, lq, rq, proper=True, unmapped_mate=False, cigar_a='1M', cigar_b='1M', hash_case=None):
        first = (99 if proper else 97) | (8 if unmapped_mate else 0)
        second = (147 if proper else 145) | (8 if unmapped_mate else 0)
        add(name, first, 'z:part', pos, cigar_a, left, lq, mate='=', mpos=pos, tlen=1)
        add(name, second, 'z:part', pos, cigar_b, right, rq, mate='=', mpos=pos, tlen=-1)
        survivor = qname_survivor(name)
        overlap_oracles.append(dict(qname=name, position=pos, first_flag=first, second_flag=second,
                                    hash_bit=survivor, hash_survivor='first_forward' if survivor else 'second_reverse',
                                    base_qualities=[lq, rq], proper=proper, unmapped_mate=unmapped_mate, hash_case=hash_case))
        return survivor
    # Select deterministic names using our own pinned X31/Wang transcription.
    # The retained literal SAM and truth include these names and the computed bit.
    def bit_one_name(prefix):
        return next(name for i in range(32) if qname_survivor(name := f'{prefix}_{i}') == 1)
    bit = pair('agree_10_15', 10, 'A', 'A', 10, 15, hash_case='agree')
    count('z:part', 10, 'A', 0 if bit else 1)
    bit = pair(bit_one_name('agree_forward'), 15, 'A', 'A', 10, 15, hash_case='agree')
    count('z:part', 15, 'A', 0 if bit else 1)
    pair('different_30_20', 20, 'A', 'C', 30, 20)
    count('z:part', 20, 'A')  # Q24, higher allele survives.
    pair('different_24_20', 30, 'A', 'C', 24, 20)  # Q19, both removed.
    bit = pair('tie_30_30', 40, 'A', 'C', 30, 30, hash_case='tie')
    count('z:part', 40, 'A' if bit else 'C', 0 if bit else 1)
    bit = pair(bit_one_name('tie_forward'), 45, 'A', 'C', 30, 30, hash_case='tie')
    count('z:part', 45, 'A' if bit else 'C', 0 if bit else 1)
    pair('anomalous', 50, 'A', 'C', 30, 30, proper=False)
    count('z:part', 50, 'A'); count('z:part', 50, 'C', 1)
    pair('mate_unmapped', 55, 'A', 'C', 30, 30, unmapped_mate=True)
    count('z:part', 55, 'A'); count('z:part', 55, 'C', 1)
    bit = pair('agree_high', 60, 'A', 'A', 80, 80, hash_case='agree')
    count('z:part', 60, 'A', 0 if bit else 1)  # Internal Q160, pileup text clips to Q93.
    for strand in (0, 1):
        for base in 'ACGTNR':
            add(f'alphabet_{strand}_{base}', 16 * strand, 'z:part', 70, '1M', base, 30)
            count('z:part', 70, 'N' if base == 'R' else base, strand)
    for flag in [0, 16, 256, 512, 1024, 4, 2048, 2064, 9]:
        add(f'flag_{flag}', flag, 'z:part', 80, '1M', 'A', 30)
    count('z:part', 80, 'A', 0, 3); count('z:part', 80, 'A', 1, 2)
    add('mq19', 0, 'z:part', 81, '1M', 'A', 30, mq=19)
    add('mq20', 16, 'z:part', 81, '1M', 'C', 30, mq=20)
    count('z:part', 81, 'C', 1)
    add('bq19', 0, 'z:part', 82, '1M', 'A', 19)
    add('bq20', 16, 'z:part', 82, '1M', 'C', 20)
    count('z:part', 82, 'C', 1)
    for pos, base in [(90, 'R'), (91, 'N')]:
        add(f'ambiguous_{pos}', 0, 'z:part', pos, '1M', base, 30)
        count('z:part', pos, 'N')
    add('long_indels', 0, 'z:part', 100, '1M12I11D1M', 'A' + 'C' * 12 + 'A', 30)
    count('z:part', 100, 'A'); count('z:part', 112, 'A')
    for pos in range(101, 112):
        count('z:part', pos, 'DEL')
    add('reverse_deletion', 16, 'z:part', 115, '1M2D1M', 'AA', 30)
    count('z:part', 115, 'A', 1); count('z:part', 118, 'A', 1)
    for pos in (116, 117):
        count('z:part', pos, 'DEL', 1)
    add('reference_skip', 0, 'z:part', 120, '1M3N1M', 'AA', 30)
    count('z:part', 120, 'A'); count('z:part', 124, 'A')
    for pos in (121, 122, 123):
        count('z:part', pos, 'SKIP')
    for prefix, pos, gap in [('pairdel', 130, 'D'), (bit_one_name('deletion_forward'), 135, 'D'),
                             ('pairskip', 140, 'N'), (bit_one_name('skip_forward'), 150, 'N')]:
        bit = pair(prefix, pos, 'AA', 'AAA', 30, 30, cigar_a=f'1M1{gap}1M', cigar_b='3M',
                   hash_case='deletion' if gap == 'D' else 'skip')
        count('z:part', pos, 'A', 0 if bit else 1)
        if gap == 'D':
            count('z:part', pos + 2, 'A', 0 if bit else 1)
            count('z:part', pos + 1, 'DEL' if bit else 'A', 0 if bit else 1)
        else:
            # htslib 1.22.1 sam.c tweak_overlap_quality's ref-skip mismatch
            # takes `continue` after advancing iref. For this 1M1N1M/3M pair
            # the next a iteration reaches EOF before reconciling the final M:
            # both trailing qualities stay Q30. resolve_cigar2 assigns the N
            # placeholder that same unadjusted following query-base quality.
            # These are source-derived counts, not an inferred molecule strand.
            count('z:part', pos + 1, 'A', 1)
            count('z:part', pos + 1, 'SKIP')
            count('z:part', pos + 2, 'A', 0)
            count('z:part', pos + 2, 'A', 1)
    for kind in ('agree', 'tie', 'deletion', 'skip'):
        assert {item['hash_bit'] for item in overlap_oracles if item['hash_case'] == kind} == {0, 1}, f'missing hash branch {kind}'
    # BAM code 0 is written as '=' in an insertion by htslib's seq_nt16_str.
    add('insertion_equal_code', 0, 'z:part', 145, '1M1I1M', 'A=A', 30)
    count('z:part', 145, 'A'); count('z:part', 146, 'A')
    # Actual >65535-operation CIGAR decoded by samtools, not a span shortcut.
    add('longcigar', 0, 'long', 1, '1M1I' * 32768, 'A' * 65536, 30)
    for pos in range(1, 32769):
        count('long', pos, 'A')
    # Primary + supplementary origin segments, and overlapping supplementary alignment observations.
    add('origin', 0, 'long', 1, '1M', 'A', 30)
    add('origin', 2048, 'long', 32768, '1M', 'C', 30)
    count('long', 1, 'A'); count('long', 32768, 'C')
    add('overlapping_segments', 0, 'long', 20, '1M', 'G', 30)
    add('overlapping_segments', 2048, 'long', 20, '1M', 'G', 30)
    count('long', 20, 'G', number=2)
    header = '@HD\tVN:1.6\tSO:unsorted\n' + ''.join(f'@SQ\tSN:{n}\tLN:{l}\n' for n, l in contigs)
    (out / 'mixture.sam').write_text(header + '@RG\tID:mixture\tSM:mixture\tPL:ILLUMINA\n' + ''.join(records))
    (out / 'zero.sam').write_text(header + '@RG\tID:zero\tSM:zero\tPL:ONT\n' + 'filtered\t0\tz:part\t1\t60\t1M\t*\t0\t0\tA\t4\tRG:Z:zero\n')
    (out / 'empty.sam').write_text(header + '@RG\tID:empty\tSM:empty\tPL:ONT\n')
    (out / 'unmapped.sam').write_text(header + '@RG\tID:unmapped\tSM:unmapped\tPL:ILLUMINA\n' + 'unplaced\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\tRG:Z:unmapped\n')
    (out / 'q9.sam').write_text(header + '@RG\tID:q9\tSM:q9\tPL:ILLUMINA\n' + 'gapq9\t0\tz:part\t1\t60\t1M1D1M\t*\t0\t0\tAA\t**\tRG:Z:q9\n')
    write(out / 'truth.json', dict(contigs=contigs, counts=[dict(contig=c, pos=p, counts=v) for (c, p), v in expected.items()], overlap_oracles=overlap_oracles,
         notes=['Exact 12000 locus at z:part position 1', 'z:part position 2 has uncalled alternative observations',
                'Proper pairs are written first forward, second reverse; samtools sort preserves encounter order at tied coordinates',
                'Quality clipping is a display limit; high agreeing-pair internal quality is 160']))
    inputs = [dict(meta=meta(track, 'paired' if track == 'mixture' else 'single', 'nanopore' if track in ('zero', 'empty') else 'illumina'),
                   bam=str(out / f'{track}.bam'), bai=str(out / f'{track}.bam.bai'), fasta=str(fasta), fai=str(fasta) + '.fai')
              for track in ('mixture', 'zero', 'empty', 'unmapped')]
    write(out / 'inputs.json', inputs)
    write(out / 'q9-inputs.json', [dict(meta=meta('q9'), bam=str(out / 'q9.bam'), bai=str(out / 'q9.bam.bai'), fasta=str(fasta), fai=str(fasta) + '.fai')])


def dense_inputs(manifest, out):
    data = json.loads(manifest.read_text())
    required = {'schema', 'schema_version', 'source_commit', 'source_run', 'reference_id', 'track_id', 'technology', 'layout', 'bam', 'bai', 'fasta', 'fai'}
    if set(data) != required or data['schema'] != 'quickalign-dense-input' or type(data['schema_version']) is not int or data['schema_version'] != 1:
        raise ValueError('Invalid dense manifest schema/keys')
    if not re.fullmatch('[0-9a-f]{40}', data['source_commit']):
        raise ValueError('Invalid dense source SHA')
    root = Path(data['source_run'])
    if not root.is_absolute() or not (root / 'RUN.txt').is_file():
        raise ValueError('Dense source has no absolute retained RUN')
    runtext = (root / 'RUN.txt').read_text()
    if re.search(r"commit:\s+" + re.escape(data['source_commit']) + r"\s+dirty:\s+no(?:\s|$)", runtext) is None:
        raise ValueError('Dense source RUN does not match clean source commit')
    record = {}
    for key in ('bam', 'bai', 'fasta', 'fai'):
        item = data[key]
        if set(item) != {'path', 'size', 'sha256'} or type(item['size']) is not int or not re.fullmatch('[0-9a-f]{64}', item['sha256']):
            raise ValueError('Invalid dense file record')
        path = Path(item['path'])
        if not path.is_absolute() or not path.resolve().is_relative_to(root.resolve()) or not path.is_file() or path.stat().st_size != item['size'] or sha(path) != item['sha256']:
            raise ValueError('Dense source path/size/hash mismatch: ' + key)
        record[key] = str(path)
    identity = meta(data['track_id'], data['layout'], data['technology'])
    identity['reference'] = data['reference_id']
    identity['id'] = data['reference_id'] + '.' + data['track_id']
    record['meta'] = identity
    out.mkdir(parents=True, exist_ok=True)
    write(out / 'inputs.json', [record])
    write(out / 'validated-dense-input.json', data)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('--dense-input', type=Path)
    args = parser.parse_args()
    if args.dense_input:
        dense_inputs(args.dense_input, args.out)
    else:
        make_fixture(args.out)
