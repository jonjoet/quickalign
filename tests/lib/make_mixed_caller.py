#!/usr/bin/env python3
"""Independent literal SAM truth for the actual caller chain; no host dependencies."""
import argparse
import hashlib
import json
import random
from pathlib import Path


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()


def dense(manifest, out):
    data = json.loads(manifest.read_text())
    expected = {'schema', 'schema_version', 'source_commit', 'source_run', 'reference_id', 'track_id',
        'technology', 'layout', 'bam', 'bai', 'fasta', 'fai'}
    if set(data) != expected or data['schema'] != 'quickalign-dense-input' or data['schema_version'] != 1:
        raise ValueError('Invalid dense input manifest schema')
    if len(data['source_commit']) != 40 or any(c not in '0123456789abcdef' for c in data['source_commit']):
        raise ValueError('Invalid dense source commit')
    source_run = Path(data['source_run'])
    if not source_run.is_absolute() or not (source_run / 'RUN.txt').is_file():
        raise ValueError('Dense source RUN.txt inaccessible')
    for name in ['bam', 'bai', 'fasta', 'fai']:
        entry = data[name]
        if set(entry) != {'path', 'size', 'sha256'} or type(entry['size']) is not int:
            raise ValueError('Invalid dense file manifest')
        path = Path(entry['path'])
        if not path.is_absolute() or not path.is_file() or path.stat().st_size != entry['size'] or digest(path) != entry['sha256']:
            raise ValueError(f'Dense {name} path/size/hash mismatch')
        if not path.resolve().is_relative_to(source_run.resolve()):
            raise ValueError('Dense source file is outside source RUN')
    meta = dict(id=f"{data['reference_id']}.{data['track_id']}", track_id=data['track_id'], label='shared dense baseline',
        technology=data['technology'], layout=data['layout'], read_names=['shared-source'], reference=data['reference_id'])
    row = dict(meta=meta, **{key: data[key]['path'] for key in ['bam', 'bai', 'fasta', 'fai']})
    (out / 'inputs.json').write_text(json.dumps([row], indent=2) + '\n')
    (out / 'dense-input.verified.json').write_text(json.dumps(data, indent=2) + '\n')
    (out / 'truth.json').write_text(json.dumps({'dense': True, 'assignments': [meta['id']], 'source': data}, indent=2) + '\n')


def make(out):
    rng = random.Random(143)
    reference = list(''.join(rng.choice('ACGT') for _ in range(600)))
    for pos in [5, 50, 100, 595]:
        reference[pos - 1] = 'A'
    sequence = ''.join(reference)
    fasta = out / 'assembly.fasta'
    fasta.write_text('>chr:fixture\n' + sequence + '\n')
    rows, truths = [], {}
    labels = [('short-reads', 'Short reads', 'illumina', 'single'),
        ('sample-id-7', 'Sample ID:7', 'nanopore', 'single'),
        ('leading-space', ' leading-space label', 'illumina', 'paired')]
    labels += [('no-calls', 'reference only', 'illumina', 'single'),
        ('all-filtered', 'filtered observations', 'nanopore', 'single'),
        ('zero-input', 'empty canonical input', 'illumina', 'single')]
    for track, label, technology, layout in labels:
        meta = dict(id=f'ref.{track}', track_id=track, label=label, technology=technology, layout=layout,
            read_names=[f'{track}.fastq'], reference='ref')
        sam = ['@HD\tVN:1.6\tSO:coordinate', '@SQ\tSN:chr:fixture\tLN:600',
            f'@RG\tID:{track}\tSM:{label}\tPL:' + ('ILLUMINA' if technology == 'illumina' else 'ONT')]
        observations = []
        if track != 'zero-input':
            for i in range(120):
                read = list(sequence)
                if track not in {'no-calls', 'all-filtered'}:
                    # Exact REF + three ALT observations, independently fixed integer truth.
                    read[49] = 'ACGT'[i // 30]
                    # Three non-reference alleles, none reference.
                    read[99] = 'CGT'[i // 40]
                flag = 16 if i % 2 else 0
                mq = 19 if track == 'all-filtered' else 60
                observations.append((f'{track}-{i}', flag, 1, mq, '600M', ''.join(read), '*', 0, 0))
        if track not in {'no-calls', 'all-filtered', 'zero-input'}:
            # Independent short event loci, separated by > haplotype length.
            for event, start, cigar, ref_len, alt in [
                ('insertion', 160, '40M2I40M', 80, None),
                ('deletion', 260, '40M2D40M', 82, None),
                ('mnp', 360, '80M', 80, None),
                ('complex', 460, '40M1D40M', 81, None)]:
                segment = sequence[start-1:start-1+ref_len]
                for i in range(40):
                    if event == 'insertion':
                        read = segment[:40] + 'GT' + segment[40:]
                    elif event == 'deletion':
                        read = segment[:40] + segment[42:]
                    elif event == 'mnp':
                        changes = ''.join('A' if b != 'A' else 'C' for b in segment[39:41])
                        read = segment[:39] + changes + segment[41:]
                    else:
                        changed = 'A' if segment[39] != 'A' else 'C'
                        read = segment[:39] + changed + segment[41:]
                    observations.append((f'{event}-{i}', 16 if i % 2 else 0, start, 60, cigar, read, '*', 0, 0))
            # The paired group contains overlapping proper mates and an independent same-sequence pair.
            if layout == 'paired':
                for i in range(30):
                    read = list(sequence[19:139]); read[30] = 'C'
                    observations.append((f'proper-{i}', 99, 20, 60, '120M', ''.join(read), '=', 20, 120))
                    observations.append((f'proper-{i}', 147, 20, 60, '120M', ''.join(read), '=', 20, -120))
            # Supplementary origin/end and overlapping segments are not discarded. Flags are intentional.
            for i in range(20):
                for pos, flag in [(1, 0), (551, 2048), (1, 2048)]:
                    read = list(sequence[pos-1:pos+49])
                    read[4 if pos == 1 else 44] = 'C' if pos == 1 else 'G'
                    observations.append((f'origin-{i}', flag, pos, 60, '50M', ''.join(read), '*', 0, 0))
            # Excluded flags and MQ19 add ALT observations but must never enter filtered input.
            for flag in [256, 512, 1024, 4]:
                observations.append((f'excluded-{flag}', flag, 1, 60, '600M', sequence, '*', 0, 0))
            observations.append(('low-mq', 0, 1, 19, '600M', sequence, '*', 0, 0))
        for name, flag, pos, mq, cigar, read, mate, mate_pos, length in observations:
            sam.append('\t'.join(map(str, [name, flag, 'chr:fixture', pos, mq, cigar, mate, mate_pos, length, read, 'I' * len(read), f'RG:Z:{track}'])))
        (out / f'{track}.sam').write_text('\n'.join(sam) + '\n')
        rows.append(dict(meta=meta, bam=str(out / f'{track}.bam'), bai=str(out / f'{track}.bam.bai'),
            fasta=str(fasta), fai=str(out / 'assembly.fasta.fai')))
        truths[track] = dict(meta=meta, expected_nonempty=track not in {'no-calls', 'all-filtered', 'zero-input'},
            usable_records=sum(not (o[1] & 1796) and o[3] >= 20 for o in observations),
            supplementary_records=sum(bool(o[1] & 2048) for o in observations),
            snv_truth={'50': {'A': 30, 'C': 30, 'G': 30, 'T': 30}, '100': {'C': 40, 'G': 40, 'T': 40}},
            # Fixed native windows of the pinned local allele grouper, derived from this fixture's
            # insertion/deletion anchors and matching flanks, never from an observed VCF.
            event_truth={
                'insertion': dict(pos=199, ref=sequence[198:203], alt=sequence[198] + 'GT' + sequence[199:203]),
                'deletion': dict(pos=299, ref=sequence[298:302], alt=sequence[298] + sequence[301]),
                'mnp': dict(pos=399, ref=sequence[398:400], alt=''.join('A' if b != 'A' else 'C' for b in sequence[398:400])),
                'complex': dict(pos=499, ref=sequence[498:501], alt=('A' if sequence[498] != 'A' else 'C') + sequence[500]),
            },
            origin_truth={'5': {'alt': 'C', 'ao': 40, 'dp': 160}, '595': {'alt': 'G', 'ao': 20, 'dp': 140}},
            native_records=8 if track not in {'no-calls', 'all-filtered', 'zero-input'} else 0,
            native_alts=12 if track not in {'no-calls', 'all-filtered', 'zero-input'} else 0,
            overlap_behavior='both proper mates contribute: 30 pairs add 60 observations; not mpileup overlap adjustment')
        if track == 'short-reads':
            # Expected module failures: canonical header identity, foreign retained tag, missing retained tag.
            for kind in ['header', 'foreign', 'missing']:
                bad = list(sam)
                if kind == 'header':
                    bad[2] = bad[2].replace('PL:ILLUMINA', 'PL:ONT')
                elif kind == 'foreign':
                    bad[3] = bad[3].replace(f'RG:Z:{track}', 'RG:Z:other')
                else:
                    bad[3] = '\t'.join(bad[3].split('\t')[:-1])
                stem = f'negative-{kind}'
                (out / (stem + '.sam')).write_text('\n'.join(bad) + '\n')
                row = dict(meta=meta, bam=str(out / (stem + '.bam')), bai=str(out / (stem + '.bam.bai')),
                    fasta=str(fasta), fai=str(out / 'assembly.fasta.fai'))
                (out / (stem + '.json')).write_text(json.dumps([row], indent=2) + '\n')
    (out / 'inputs.json').write_text(json.dumps(rows, indent=2) + '\n')
    (out / 'truth.json').write_text(json.dumps({'dense': False, 'groups': truths}, indent=2) + '\n')
    (out / 'query.bed').write_text('chr:fixture\t49\t50\n')


def iupac_probe(out):
    """Five isolated native cases; expected N shapes fixed from pinned source before execution."""
    rng = random.Random(809)
    reference = list(''.join(rng.choice('ACGT') for _ in range(200)))
    reference[99] = 'A'
    assert reference[98] == 'C'
    expectations = []
    # Literal N is unchanged by FBFasta.cpp normalization. N>A counts every A read;
    # CN>TA,CA includes 20 upstream-T reads and 80 baseline-C reads, neither matching CN.
    for base, offset in [('R', 0), ('R', 1), ('A', 1), ('N', 0), ('N', 1)]:
        track = f'probe-{base.lower()}-up{offset}'
        directory = out / track
        directory.mkdir()
        seq = list(reference)
        seq[99] = base
        (directory / 'assembly.fasta').write_text('>probe\n' + ''.join(seq) + '\n')
        sam = ['@HD\tVN:1.6\tSO:coordinate', '@SQ\tSN:probe\tLN:200',
            f'@RG\tID:{track}\tSM:{track}\tPL:ILLUMINA']
        for i in range(100):
            read = list(reference)
            if offset and i < 20:
                read[98] = 'T'
            sam.append('\t'.join(map(str, [f'read-{i}', 16 if i % 2 else 0, 'probe', 1, 60,
                '200M', '*', 0, 0, ''.join(read), 'I' * 200, f'RG:Z:{track}'])))
        (directory / 'reads.sam').write_text('\n'.join(sam) + '\n')
        meta = dict(id=f'probe.{track}', track_id=track, label=track, technology='illumina',
            layout='single', read_names=['reads.fastq'], reference='probe')
        row = dict(meta=meta, bam=str(directory / 'reads.bam'), bai=str(directory / 'reads.bam.bai'),
            fasta=str(directory / 'assembly.fasta'), fai=str(directory / 'assembly.fasta.fai'))
        if base == 'A':
            profile = dict(contig='probe', pos=99, ref='C', alts=['T'], dp=100, ro=80,
                aos=[20], forwards=[10], reverses=[10])
            fractions = ['0.2']
        elif offset:
            profile = dict(contig='probe', pos=99, ref='CN', alts=['TA', 'CA'], dp=100, ro=0,
                aos=[20, 80], forwards=[10, 40], reverses=[10, 40])
            fractions = ['0.2', '0.8']
        else:
            profile = dict(contig='probe', pos=100, ref='N', alts=['A'], dp=100, ro=0,
                aos=[100], forwards=[50], reverses=[50])
            fractions = ['1']
        diagnostic = None
        if base == 'R':
            window = 'CR' if offset else 'R'
            diagnostic = (f"VCF REF sequence mismatch at record 1, contig 'probe', POS {profile['pos']}, "
                f"REF length {len(profile['ref'])}: native REF {profile['ref']!r}; FASTA {window!r}; "
                'native N opposite non-ACGTN FASTA ambiguity; exact REF matching required')
        truth = dict(track_id=track, expected_negative=base == 'R', native_records=[profile],
            accepted_fractions=fractions, diagnostic=diagnostic,
            basis='independent 100 literal SAM observations and pinned FBFasta/AlleleParser static N normalization prediction')
        (directory / 'inputs.json').write_text(json.dumps([row], indent=2) + '\n')
        (directory / 'probe-truth.json').write_text(json.dumps(truth, indent=2) + '\n')
        expectations.append(truth)
    (out / 'probe-truth.json').write_text(json.dumps(dict(cases=expectations,
        mandatory_command='bash tests/mixed_caller.sh --iupac-probe; separate from the default focused gate'), indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('--dense-input', type=Path)
    parser.add_argument('--iupac-probe', action='store_true')
    args = parser.parse_args()
    if args.iupac_probe:
        iupac_probe(args.out)
    elif args.dense_input:
        dense(args.dense_input, args.out)
    else:
        make(args.out)
