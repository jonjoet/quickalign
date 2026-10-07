#!/usr/bin/env python3
"""Deterministic FASTQ mixtures and pre-alignment integer truth for the integration gate."""
import csv
import gzip
import json
import random
import sys
from pathlib import Path


def reverse(seq):
    return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def fastq(path, records):
    with gzip.GzipFile(filename='', fileobj=path.open('wb'), mode='wb', mtime=0) as out:
        for name, seq in records:
            out.write(f'@{name}\n{seq}\n+\n{"I" * len(seq)}\n'.encode())


def main(out):
    out.mkdir(parents=True)
    rng = random.Random(715)
    seq = list(''.join(rng.choices('ACGT', k=2000)))
    seq[499] = 'A'
    # Unique anchors make literal event identity inspectable without normalization ambiguity.
    seq[899:905] = 'ACGTAC'
    seq[1199:1205] = 'CGTACG'
    seq[1499:1505] = 'GACGTA'
    seq = ''.join(seq)
    for ref in ('alpha', 'beta'):
        (out / f'{ref}.fasta').write_text(f'>chr1\n{seq}\n>uncovered\n' + 'CGAT' * 50 + '\n')
    (out/'alpha.gff3').write_text('##gff-version 3\nchr1\tfixture\tgene\t400\t1600\t.\t+\t.\tID=mixed;Name=Mixed_fixture\n')
    groups = [('Short reads', 'short-reads', 'illumina', 'single', [40, 30, 20, 10]),
              ('Sample ID:7', 'sample-id-7', 'illumina', 'paired', [70, 10, 10, 10]),
              (' leading space', 'leading-space', 'illumina', 'interleaved', [10, 30, 30, 30]),
              ('ONT mixture', 'ont-mixture', 'nanopore', 'single', [60, 20, 10, 10]),
              ('No calls', 'no-calls', 'illumina', 'single', [100, 0, 0, 0]),
              ('Zero mapped', 'zero-mapped', 'nanopore', 'single', [0, 0, 0, 0])]
    rows=[]; truth={}
    for label, track, tech, layout, counts in groups:
        records=[]; mates=[]; alleles=''.join(base*n for base,n in zip('ACGT', counts))
        if track == 'zero-mapped':
            records=[(f'z{i}', 'A'*400) for i in range(20)]
        else:
            for i, base in enumerate(alleles):
                genome=seq[:499]+base+seq[500:]
                if tech=='nanopore':
                    read=genome[100:1900]
                else:
                    read=genome[300:550]
                if layout in ('paired','interleaved'):
                    a=(f'r{i}/1', read); b=(f'r{i}/2', reverse(genome[600:850]))
                    if layout=='paired':records.append(a);mates.append(b)
                    else:records.extend((a,b))
                else:
                    records.append((f'r{i}', reverse(read) if i%2 else read))
            # Independent event families: 20% insertion, deletion and MNP in short single-end data.
            if track=='short-reads':
                events=[(900,seq[899],seq[899]+'TT'), (1200,seq[1199:1202],seq[1199]),
                        (1500,seq[1499:1501],'TC')]
                for pos, ref, alt in events:
                    for i in range(100):
                        genome=seq[:pos-1]+(alt if i<20 else ref)+seq[pos-1+len(ref):]
                        read=genome[pos-101:pos+149]
                        records.append((f'e{pos}-{i}',reverse(read) if i%2 else read))
        first=f'{track}.fastq.gz'; second=f'{track}-R2.fastq.gz' if layout=='paired' else ''
        fastq(out/first,records)
        if second:fastq(out/second,mates)
        refs=['alpha','beta'] if track in ('short-reads','ont-mixture') else ['alpha']
        for ref in refs:rows.append([label,tech,layout,first,second,ref])
        truth[track]={'label':label,'technology':tech,'layout':layout,'base_counts':dict(zip('ACGT',counts)),
                      'references':refs,'events':events if track=='short-reads' else []}
    for filename, data in [('reads.csv',rows),('reduced.csv',[r for r in rows if not(r[0]=='ONT mixture' and r[-1]=='alpha')])]:
        with (out/filename).open('w') as f:
            w=csv.writer(f);w.writerow(['label','technology','layout','read1','read2','reference']);w.writerows(data)
    with (out/'references.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['id','fasta','gff']);w.writerows([['alpha','alpha.fasta','alpha.gff3'],['beta','beta.fasta','']])
    (out/'truth.json').write_text(json.dumps({'position':500,'contig':'chr1','groups':truth,'reference_positions':2200},indent=2)+'\n')


if __name__=='__main__':main(Path(sys.argv[1]))
