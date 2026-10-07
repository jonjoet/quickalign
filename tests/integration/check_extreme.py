#!/usr/bin/env python3
"""Dense baseline and same-snapshot explicit resume, retaining source identity and resource evidence."""
import csv
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'bin'))
from qa_bundle import validate_bundle


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def identity(run):
    line=(run/'RUN.txt').read_text().splitlines()[0]
    m=re.fullmatch(r'commit:\s+([0-9a-f]{40})\s+dirty: (yes|no)',line)
    assert m, line
    return {'commit':m[1],'dirty':m[2],'snapshot':sha(run/'source.sha256')}


def main(bundle, pairs, mixed=False, skip=False):
    bundle=Path(bundle); records=2*int(pairs)
    assert records>2_500_000, 'Extreme fixture must exceed the established full-renderer failure threshold'
    manifest=validate_bundle(bundle); (group,)=manifest['read_groups']
    assert manifest['schema_version']==(4 if mixed or skip else 3)
    assert group['counts']['total']>=records
    full=group['full']; assert full['over_ceiling'] and full['densest_window']['count']>=.99*records
    (level,)=group['display_levels']; assert level['tag']=='1M'
    if skip:
        assert level['status']=='skipped'
        assert not list((bundle/'alignments/display').glob('*'))
        config=json.loads((bundle/'config.json').read_text())
        assert group['track_id'] not in config['defaultSession']['views'][0]['init']['tracks']
        assert group['default_track_id']==group['track_id']
    else:
        assert level['status']=='built'
        count=level['densest_window']['count']; assert 950_000<=count<=1_050_000 and count<=manifest['display_policy']['ceiling']
        assert group['default_track_id']==f"{group['track_id']}:display-1M"
    if mixed:
        product=group['mixed_population']['composition']; meta=product['metadata']
        with gzip.open(bundle/product['directory']/'counts.tsv.gz','rt') as f: rows=list(csv.DictReader(f,delimiter='\t'))
        assert len(rows)==12447 and max(int(r['acgt_depth']) for r in rows)>8000
        assert sum(int(r['acgt_depth']) for r in rows)==meta['counts']['acgt_observations']
        assert meta['policy']['max_depth_argument']==0
        caller=group['mixed_population']['caller']['metadata']
        assert caller['policy']['coverage_limit'] is None
    else: assert 'mixed_population' not in group
    print(f'check_extreme: PASS mixed={mixed}, skip={skip}, densest={full["densest_window"]["count"]}')
    return manifest


def reuse(source, run, pairs):
    source,run=Path(source),Path(run)
    assert (source/'RESULTS.txt').read_text().startswith('PASS'), 'Source must be a passed feature baseline'
    assert identity(source)==identity(run), 'Refuse different source commit/dirty snapshot'
    proof=json.loads((source/'dense-source.json').read_text())
    assert proof['mixed'] is False and proof['skip'] is False and proof['pairs']==int(pairs)==4000000
    assert proof['identity']==identity(run)
    for item in proof['files']:
        p=Path(item['path']); assert p.is_file() and p.stat().st_size==item['size'] and sha(p)==item['sha256'],p
    assert Path(proof['work_dir'])==source/'work' and (source/'work').is_dir()
    for task in proof['trace']:
        work=Path(task['workdir'])
        assert work.is_dir() and (work/'.exitcode').read_text().strip()=='0', 'Source task work missing; refuse dense realignment'
    # Cache is explicitly retained by the source RUN; may be a shared evidence wrapper cache.
    cache=Path(proof['cache_dir']); assert cache.is_absolute()
    (run/'source-session.txt').write_text(proof['session']+'\n')
    (run/'source-cache.txt').write_text(str(cache)+'\n')
    (run/'reuse.json').write_text(json.dumps(proof,indent=2)+'\n')
    print('Verified same snapshot baseline, exact four source payloads and FASTQs:',source)


def finish(run, pairs, mixed, skip, source, cache):
    run,source,cache=Path(run),Path(source),Path(cache); mixed=mixed=='true';skip=skip=='true'
    bundle=run/'results/jbrowse/plasmid.jbrowse'; manifest=main(bundle,pairs,mixed,skip)
    rows=list(csv.DictReader((run/'results/pipeline_info/execution_trace_extreme.txt').open(),delimiter='\t'))
    assert rows and all(r['status'] in ('COMPLETED','CACHED') and r['exit']=='0' for r in rows)
    stages=lambda stage:[r for r in rows if r['name'].split(' (')[0].split(':')[-1]==stage]
    for stage in ['SAMTOOLS_CALLING_INPUT','FREEBAYES_CALL','FREEBAYES_SUMMARY','HTSLIB_CALLED_VARIANTS','FREEBAYES_PRODUCTS',
                  'SAMTOOLS_COMPOSITION_PILEUP','COMPOSITION_SUMMARY','HTSLIB_COMPOSITION_COUNTS','UCSC_COMPOSITION_BIGWIG','COMPOSITION_PRODUCTS']:
        assert len(stages(stage))==(1 if mixed else 0),stage
    assert len(stages('DISPLAY_SKIPPED'))==(1 if skip else 0)
    for stage in ('SAMTOOLS_DISPLAY','DISPLAY_LEVEL'): assert len(stages(stage))==(0 if skip else 1)
    files=[p for p in (source/'input').iterdir() if p.is_file()]
    group=manifest['read_groups'][0];tid=group['track_id']
    files += [bundle/'alignments'/f'{tid}.bam',bundle/'alignments'/f'{tid}.bam.bai',bundle/'reference/assembly.fasta',bundle/'reference/assembly.fasta.fai']
    history=(cache/'history').read_text().splitlines()[-1].split('\t'); session=history[5]
    assert re.fullmatch(r'[0-9a-f-]{36}',session)
    evidence={'identity':identity(run),'pairs':int(pairs),'mixed':mixed,'skip':skip,'session':session,'source_run':str(source),
              'cache_dir':str(cache),'work_dir':str(source/'work'),
              'files':[{'path':str(p),'size':p.stat().st_size,'sha256':sha(p)} for p in files],
              'new_work':[r['workdir'] for r in rows if r['status']=='COMPLETED'],
              'reused_work':[r['workdir'] for r in rows if r['status']=='CACHED'], 'trace':rows,
              'measurement':'Nextflow task monitor sampled peak_rss bytes, realtime milliseconds; not exact kernel maxima'}
    if source!=run:
        prior=json.loads((run/'reuse.json').read_text())
        for r in rows:
            if r['name'].split(' (')[0].split(':')[-1] in ('PREPARE_REFERENCE','SAMTOOLS_FAIDX','BWAMEM2_INDEX','CHECK_READS','BWAMEM2_MEM','SAMTOOLS_FLAGSTAT','DISPLAY_WINDOWS','WINDOW_COUNTS','MOSDEPTH','UCSC_BEDGRAPHTOBIGWIG'):
                assert r['status']=='CACHED',('Refuse heavy realignment/cache loss',r)
        for old in prior['files']:
            p=Path(old['path']);assert sha(p)==old['sha256'],p
        for item in evidence['files'][-4:]:
            old=next(x for x in prior['files'] if Path(x['path']).name==Path(item['path']).name)
            assert item['sha256']==old['sha256']
        evidence['source_session']=prior['session']
    if mixed:
        for stage in ('FREEBAYES_CALL','SAMTOOLS_COMPOSITION_PILEUP','COMPOSITION_SUMMARY'):
            r=stages(stage)[0];assert int(r['peak_rss'])>0 and int(r['realtime'])>0,r
        caller=Path(stages('FREEBAYES_CALL')[0]['workdir'])/'native.vcf'
        assert sha(caller)==sha(bundle/group['mixed_population']['caller']['directory']/'native.vcf')
        pileup=Path(stages('SAMTOOLS_COMPOSITION_PILEUP')[0]['workdir'])/'full.pileup.gz'
        total=longest=0
        with gzip.open(pileup,'rb') as f:
            for line in f:total+=len(line);longest=max(longest,len(line))
        evidence['pileup']={'compressed_bytes':pileup.stat().st_size,'uncompressed_bytes':total,'max_line_bytes':longest}
        evidence['products']=[{'path':str(p),'size':p.stat().st_size} for p in (bundle/'mixed').rglob('*') if p.is_file()]
    (run/'dense-source.json').write_text(json.dumps(evidence,indent=2)+'\n')
    print('Source/session/work/resource evidence:',run/'dense-source.json')


if __name__=='__main__':
    if sys.argv[1] in ('reuse','finish'): {'reuse':reuse,'finish':finish}[sys.argv[1]](*sys.argv[2:])
    else: main(*sys.argv[1:])
