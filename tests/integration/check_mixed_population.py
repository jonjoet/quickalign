#!/usr/bin/env python3
"""Nonvacuous actual-pipeline contracts and pre-alignment mixture truth; no caller parser oracle reuse."""
import csv
import gzip
import hashlib
import json
import shutil
import sys
import zipfile
from decimal import Decimal
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO/'bin'))
from qa_bundle import validate_bundle
from check_bundles import check_relocation, check_zip

CALLER = {'SAMTOOLS_CALLING_INPUT','FREEBAYES_CALL','FREEBAYES_SUMMARY','HTSLIB_CALLED_VARIANTS','FREEBAYES_PRODUCTS'}
COMPOSITION = {'SAMTOOLS_COMPOSITION_PILEUP','COMPOSITION_SUMMARY','HTSLIB_COMPOSITION_COUNTS','UCSC_COMPOSITION_BIGWIG','COMPOSITION_PRODUCTS'}
CANONICAL = {'PREPARE_REFERENCE','SAMTOOLS_FAIDX','TABIX_BGZIPTABIX','BWAMEM2_INDEX','CHECK_READS','BWAMEM2_MEM','MINIMAP2_ALIGN','SAMTOOLS_FLAGSTAT','DISPLAY_WINDOWS','WINDOW_COUNTS','MOSDEPTH','UCSC_BEDGRAPHTOBIGWIG'}
DISPLAY = {'SAMTOOLS_DISPLAY','DISPLAY_LEVEL','DISPLAY_SKIPPED'}


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024), b''):h.update(block)
    return h.hexdigest()


def trace(case):
    paths=list((case/'results/pipeline_info').glob('execution_trace_*.txt'))
    path=case/'results/pipeline_info'/f'execution_trace_{case.name}.txt'
    assert path in paths, path
    rows=list(csv.DictReader(path.open(),delimiter='\t'))
    assert rows and all(r['status'] in ('COMPLETED','CACHED') and r['exit']=='0' for r in rows)
    for row in rows:
        row['stage']=row['name'].split(' (')[0].split(':')[-1]
        row['tag']=row['name'].split(' (')[-1].rstrip(')')
    assert len({r['name'] for r in rows}) == len(rows)
    return rows


def one(rows,stage,tag):
    found=[r for r in rows if r['stage']==stage and r['tag']==tag]
    assert len(found)==1,(stage,tag,found)
    return Path(found[0]['workdir'])


def minimal(pos, ref, alt):
    # Test-only equivalence of synthetic edits: preserve native product representation unchanged.
    while len(ref)>1 and len(alt)>1 and ref[-1]==alt[-1]: ref,alt=ref[:-1],alt[:-1]
    while len(ref)>1 and len(alt)>1 and ref[0]==alt[0]: pos,ref,alt=pos+1,ref[1:],alt[1:]
    return pos,ref,alt


def state(run,name):
    case=run/name; rows=trace(case)
    truth=json.loads((run/'input/truth.json').read_text())
    enabled=name not in ('default','explicit-false','skip-only','off')
    skip=name in ('skip','skip-only','skip-again','skip-seed','skip-targets','skip-ceiling')
    targets=[30,40] if name in ('targets','skip-targets','skip-ceiling') else [40]
    expected={ref:[t for t,g in truth['groups'].items() if ref in g['references'] and not(name=='reduced' and ref=='alpha' and t=='ont-mixture')] for ref in ('alpha','beta')}
    n=sum(map(len,expected.values()))
    for stage in CALLER|COMPOSITION:
        assert sum(r['stage']==stage for r in rows)==(n if enabled else 0),(stage,name)
    for stage in DISPLAY:
        count=n if stage=='DISPLAY_SKIPPED' and skip else n*len(targets) if stage!='DISPLAY_SKIPPED' and not skip else 0
        assert sum(r['stage']==stage for r in rows)==count,(name,stage,count)
    assert sum(r['stage'] in ('BWAMEM2_MEM','MINIMAP2_ALIGN') for r in rows)==n
    assert (case/'results/intermediates').exists()==(name=='publication')
    hashes={}; browser={}
    for ref,tracks in expected.items():
        bundle=case/'results/jbrowse'/f'{ref}.jbrowse'; manifest=validate_bundle(bundle)
        assert manifest['schema_version']==(4 if enabled or skip else 3)
        assert [g['track_id'] for g in manifest['read_groups']]==tracks
        assert ('freebayes' in manifest['tool_versions'])==enabled
        assert ('jbrowse' in manifest['tool_versions'])==(ref=='alpha')
        assert manifest['display_policy']['targets']==targets
        assert manifest['display_policy']['seed']==(43 if name in ('seed','skip-seed','skip-targets','skip-ceiling') else 42)
        assert manifest['display_policy']['ceiling']==(250 if name in ('ceiling','skip-ceiling') else 200)
        assert len(list((case/'results/jbrowse').glob('*.jbrowse')))==2
        config=json.loads((bundle/'config.json').read_text()); trackids={t['trackId'] for t in config['tracks']}
        assert (bundle/'mixed').exists()==enabled
        assert not skip or not any((bundle/'alignments/display').glob('*'))
        init=config['defaultSession']['views'][0]['init']['tracks']
        first=manifest['read_groups'][0]
        assert (first['default_track_id'] in init)==(not(skip and first['full']['over_ceiling']))
        bundle_work=one(rows,'JBROWSE_BUNDLE',ref)
        staged=list((bundle_work/'inputs/versions').glob('*.yml'))
        # Per-reference prerequisites + per-group 3 canonical, density+coverage 3, executed levels, analyses.
        assert len(staged)==(5 if ref=='alpha' else 4)+len(tracks)*(6+(1 if skip else 2*len(targets))+(10 if enabled else 0))+(1 if ref=='alpha' else 0)
        owned_stages=CANONICAL|DISPLAY|CALLER|COMPOSITION|{'JBROWSE_TEXT_INDEX'}
        expected_paths={Path(r['workdir'])/'versions.yml' for r in rows if r['stage'] in owned_stages and
                        (r['tag']==ref or (r['stage']=='CHECK_READS' and r['tag'] in tracks) or
                         any(r['tag']==f'{ref}.{t}' or r['tag'].startswith(f'{ref}.{t}:') for t in tracks))}
        assert {p.resolve() for p in staged}=={p.resolve() for p in expected_paths},(ref,'version ownership')
        for group in manifest['read_groups']:
            tid=group['track_id']; key=f'{ref}.{tid}'; spec=truth['groups'][tid]
            assert group['label']==spec['label']
            assert [l['status'] for l in group['display_levels']]==(['skipped']*len(targets) if skip else ['built' if group['full']['densest_window']['count']>t else 'not_needed' for t in targets])
            alignment=one(rows,'MINIMAP2_ALIGN' if spec['technology']=='nanopore' else 'BWAMEM2_MEM',key)
            bam=bundle/'alignments'/f'{tid}.bam'
            assert sha(bam)==sha(alignment/f'{tid}.bam')
            hashes[key]={'bam':sha(bam),'coverage':sha(bundle/group['coverage']['file'])}
            if not enabled:
                assert 'mixed_population' not in group
                assert not any(t.startswith(tid+':composition') or t==tid+':variants' for t in trackids)
                continue
            mixed=group['mixed_population']; product_hashes={}
            for kind,stage in [('caller','FREEBAYES_PRODUCTS'),('composition','COMPOSITION_PRODUCTS')]:
                entry=mixed[kind]; source=one(rows,stage,key)/f'{tid}.{kind}'; dest=bundle/entry['directory']
                meta=json.loads((dest/'analysis.json').read_text()); assert meta==entry['metadata']
                if name=='publication':
                    published=case/'results/intermediates/mixed'/ref/tid/kind
                    assert {f.name for f in published.iterdir()}=={f.name for f in dest.iterdir()}
                    assert all(sha(f)==sha(published/f.name) for f in dest.iterdir())
                assert meta['source']=='canonical_full_bam'
                for file in dest.iterdir():
                    assert sha(file)==sha(source/file.name)
                    product_hashes[f'{kind}/{file.name}']=sha(file)
                if kind=='caller':
                    native=one(rows,'FREEBAYES_CALL',key)/'native.vcf'
                    assert sha(native)==sha(dest/'native.vcf')
            hashes[key]['products']=product_hashes
            counts_path=bundle/mixed['composition']['directory']/'counts.tsv.gz'
            with gzip.open(counts_path,'rt') as f:counts=list(csv.DictReader(f,delimiter='\t'))
            assert len(counts)==truth['reference_positions']
            locus=next(r for r in counts if r['#contig']=='chr1' and r['pos']=='500')
            observed={b:int(locus[b+'_fwd'])+int(locus[b+'_rev']) for b in 'ACGT'}
            assert observed==spec['base_counts'],(key,observed,spec['base_counts'])
            assert all(int(r['pileup_depth'])==0 for r in counts if r['#contig']=='uncovered')
            policy=mixed['caller']['metadata']['policy']
            assert policy['min_alt_fraction']==('0.3' if name=='fraction' else '0.05')
            assert policy['min_alt_count']==(31 if name=='count' else 5)
            assert policy['min_depth']==(101 if name=='depth' else 20)
            assert policy['min_alt_strand']==(1 if name=='strand' else 0)
            cmeta=mixed['composition']['metadata']; assert cmeta['counts']['reference_positions']==2200
            assert (cmeta['fraction_status']=='no_usable_bases')==(tid=='zero-mapped')
            assert (mixed['tracks']['composition'] is None)==(tid=='zero-mapped')
            with gzip.open(bundle/mixed['caller']['directory']/'alleles.tsv.gz','rt') as f: alleles=list(csv.DictReader(f,delimiter='\t'))
            native_records=[line.split('\t') for line in (bundle/mixed['caller']['directory']/'native.vcf').read_text().splitlines() if not line.startswith('#')]
            for allele in alleles:
                raw=native_records[int(allele['source_record'])-1]
                assert (raw[0],raw[1],raw[3],raw[4].split(',')[int(allele['source_alt'])-1])==(allele['contig'],allele['pos'],allele['ref'],allele['alt'])
            if tid not in ('zero-mapped','no-calls'):
                snps={r['alt']:r for r in alleles if r['contig']=='chr1' and r['pos']=='500' and r['ref']=='A'}
                # Candidate thresholds can suppress emitted rows; each surviving one must match independent counts.
                policy=mixed['caller']['metadata']['policy']
                required={b for b in 'CGT' if spec['base_counts'][b]>=policy['min_alt_count'] and Decimal(spec['base_counts'][b])/100>Decimal(policy['min_alt_fraction']) and policy['min_depth']<=100}
                assert required<=snps.keys(),(key,required,snps)
                for b,row in snps.items():
                    assert int(row['dp'])==100 and int(row['ao'])==spec['base_counts'][b],(key,row)
                if name in ('enabled','skip') and tid=='short-reads':
                    for pos,r,a in spec['events']:
                        assert any(minimal(int(x['pos']),x['ref'],x['alt'])==minimal(pos,r,a) and int(x['ao'])==20 and int(x['dp'])==100 for x in alleles),(pos,r,a,alleles)
            else:
                assert not alleles and mixed['caller']['metadata']['status']=='no_accepted_variants'
            browser[tid]={'contig':'chr1','start':399,'end':1600,'position':500,'bases':observed,
                          'accepted':[r for r in alleles if r['accepted']=='true']}
        check_zip(bundle)
        with zipfile.ZipFile(bundle.with_name(bundle.name+'.zip')) as z:
            for file in (bundle/'mixed').rglob('*'):
                if file.is_file(): assert hashlib.sha256(z.read(f'{bundle.name}/{file.relative_to(bundle)}')).hexdigest()==sha(file)
        (case/f'{ref}-browser-truth.json').write_text(json.dumps(browser,indent=2)+'\n')
    (case/'hashes.json').write_text(json.dumps(hashes,sort_keys=True,indent=2)+'\n')
    (case/'trace-summary.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(f'PASS {name}: {n} assignments, {len(rows)} tasks; actual schema, versions, native/BAM identity and independent counts')


def cache(run,previous,name):
    before=json.loads((run/previous/'hashes.json').read_text()); after=json.loads((run/name/'hashes.json').read_text())
    rows=trace(run/name)
    assert before.keys()>=after.keys() or before.keys()==after.keys()
    for key in after:
        assert before[key]['bam']==after[key]['bam'] and before[key]['coverage']==after[key]['coverage']
    must=CANONICAL.copy()
    changed_caller=name.removesuffix('-reset') in ('fraction','count','depth','strand') or previous in ('fraction','count','depth','strand')
    if name not in ('enabled','reenabled'):
        must |= COMPOSITION
        if changed_caller:
            must.add('SAMTOOLS_CALLING_INPUT')
            if name.startswith('strand') or previous=='strand':must.add('FREEBAYES_CALL')
        else: must |= CALLER
    selected=[r for r in rows if r['stage'] in must]
    assert len(selected)>=30,(name,len(selected))
    assert all(r['status']=='CACHED' for r in selected),[(r['name'],r['status']) for r in selected if r['status']!='CACHED']
    if not changed_caller:
        for key in after:
            if 'products' in before[key] and 'products' in after[key]:assert before[key]['products']==after[key]['products'],key
    else:
        for key in after:
            assert {k:v for k,v in before[key]['products'].items() if k.startswith('composition/')}=={k:v for k,v in after[key]['products'].items() if k.startswith('composition/')}
        assert all(r['status']=='CACHED' for r in rows if r['stage'] in DISPLAY)
    if name in ('fraction','count','depth','strand'):
        rerun={'FREEBAYES_SUMMARY','FREEBAYES_PRODUCTS'} | ({'FREEBAYES_CALL'} if name!='strand' else set())
        assert all(r['status']=='COMPLETED' for r in rows if r['stage'] in rerun)
    if name=='reduced':
        assert all(r['status']=='CACHED' for r in rows if r['tag']=='beta' and r['stage'].startswith('JBROWSE_'))
    print(f'PASS {previous} -> {name}: {len(selected)} required cached tasks, unchanged source/coverage and applicable products')


def relocate(run,name):
    for ref in ('alpha','beta'):
        bundle=run/name/'results/jbrowse'/f'{ref}.jbrowse'
        check_relocation(bundle,run/name)
        moved=run/name/'moved dir $\'"&'/bundle.name
        validate_bundle(moved)
        shutil.copyfile(run/name/f'{ref}-browser-truth.json',moved/'browser-truth.json')
        print(moved)


def numeric(run):
    truth=json.loads((run/'input/truth.json').read_text())
    checked=0
    for ref in ('alpha','beta'):
        for track,g in truth['groups'].items():
            if ref not in g['references']:continue
            directory=run/'index'/ref/track
            rows=(directory/'counts.query.tsv').read_text().splitlines()
            assert len(rows)==1
            fields=rows[0].split('\t')
            assert fields[:3]==['chr1','500','A'] and int(fields[4])==sum(g['base_counts'].values())
            observed={b:int(fields[5+i*2])+int(fields[6+i*2]) for i,b in enumerate('ACGT')}
            assert observed==g['base_counts']
            variants=(directory/'variants.query.vcf').read_text().splitlines()
            assert len(variants)==(0 if track in ('zero-mapped','no-calls') else 3)
            for path in directory.glob('*.bedgraph'):
                graph=[line.split('\t') for line in path.read_text().splitlines()]
                at=[float(v) for c,s,e,v in graph if c=='chr1' and int(s)<=499<int(e)]
                assert len(at)==1
                total=sum(g['base_counts'].values())
                expected=total if path.stem=='depth' else g['base_counts'][path.stem]/total
                assert abs(at[0]-expected)<1e-6,(path,at,expected)
                uncovered=[float(v) for c,s,e,v in graph if c=='uncovered']
                assert uncovered and set(uncovered)=={0} if path.stem=='depth' else not uncovered
            assert len(list(directory.glob('*.bedgraph')))==(1 if track=='zero-mapped' else 5)
            checked+=1
    assert checked==8
    print('PASS: 8 actual count/VCF indexes and all 36 BigWigs decoded against independent locus truth; undefined gaps preserved')


if __name__=='__main__':
    mode,root,*args=sys.argv[1:]
    {'state':state,'cache':cache,'relocate':relocate,'numeric':numeric}[mode](Path(root),*args)
