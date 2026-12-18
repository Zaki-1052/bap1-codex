# investigations/acquisition/normal_h3k4.py
"""Align normal Parmar H3K4 libraries to the historical and full mm10 references on identical reads."""
from tiles import *
from argparse import ArgumentParser
import re,json,shutil
import xml.etree.ElementTree as ET
sys.path.insert(0,str(R/'investigations/fragments'))
import align

META=W/'retained/polycomb/parmar'
FOLDER=KEEP/'normal'
RECORD=TAB/'normal'
TEMP=W/'scratch/acquisition/normal'
INDEX={'lab':align.INDEX,'full':W/'reference_data/mm10_full/mm10'}


def panel(mark):
    # As in the Polycomb analyst's parmar_metadata.py, check labels against the actual files and
    # BioSample attributes. The generic study experiment titles are spreadsheet expressions.
    refs=read(META/'ena.tsv').set_index('run_accession')
    bio={q.get('accession'):q for q in ET.parse(META/'biosample.xml').iter('BioSample')}
    row=[]
    for q in ET.parse(META/'sra.xml').iter('EXPERIMENT_PACKAGE'):
        s=q.find('SAMPLE')
        name=s.get('alias')
        if not name.startswith(mark+'Cerebellum'):continue
        g=re.fullmatch(mark+r'Cerebellum(Early|Late)([12])',name)
        assert g is not None
        r=q.find('RUN_SET/RUN')
        run=r.get('accession')
        code=s.findtext('./IDENTIFIERS/EXTERNAL_ID[@namespace="BioSample"]')
        b=bio[code]
        assert refs.loc[run,'sample_accession']==code and b.findtext('.//Id[@db_label="Sample name"]')==name
        at={v.get('attribute_name'):v.text for v in b.iter('Attribute')}
        stage='P12' if g[1]=='Early' else 'P94'
        obs={t.findtext('TAG'):t.findtext('VALUE') for t in s.iter('SAMPLE_ATTRIBUTE')}
        assert all(obs[f]==t for f,t in at.items())
        assert at['age']==stage[1:]+'d' and at['tissue']=='cerebellum' and at['sex']=='male'
        assert at['strain']=='C57BL/6J' and at['modification']==name+'.bw'
        assert r.get('alias')==name+('.bed' if stage=='P12' else '.bw') and q.find('.//LIBRARY_LAYOUT/PAIRED') is not None
        raw=sorted([f for f in r.iter('SRAFile') if f.get('supertype')=='Original'],key=lambda f:f.get('filename'))
        assert [f.get('filename') for f in raw]==[name+'R1.fastq.gz',name+'R2.fastq.gz']
        archive,=[f for f in r.iter('SRAFile') if f.get('semantic_name')=='SRA Normalized']
        assert archive.get('url')==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
        n=int(r.get('total_spots'));nb=int(r.get('total_bases'))
        assert refs.loc[run,'read_count']==n and refs.loc[run,'base_count']==nb==202*n
        row.append(dict(run_accession=run,public_name=name,sample=code,label=at['modification'],stage=stage,rep=int(g[2]),
                     tissue=at['tissue'],sex=at['sex'],strain=at['strain'],collection=at['collection_date'],
                     run_label=r.get('alias'),title=q.findtext('EXPERIMENT/TITLE'),url1=np.nan,url2=np.nan,spots=n,bases=nb,
                     original1=raw[0].get('md5'),original2=raw[1].get('md5'),archive=archive.get('url'),
                     md5=archive.get('md5'),bytes=int(archive.get('size'))))
    v=pd.DataFrame(row).sort_values(['rep','stage'])
    assert len(v)==4 and v.groupby('stage').rep.nunique().eq(2).all()
    lab=read(R/'investigations/fragments/results/public_metadata.tsv')
    assert not v['sample'].isin(lab.sample_accession).any()
    assert not set(v.original1)&set(lab.md51) and not set(v.original2)&set(lab.md52)
    print(v[['run_accession','public_name','stage','collection','spots','bytes']].to_string(index=False),flush=True)
    return v


def storage():
    available=shutil.disk_usage(W).free/2**30
    if available<61:raise RuntimeError(f'check free space for one archive at {available:.2f} GiB')
    return available


def setup():
    for d in [FOLDER,RECORD,TEMP]:d.mkdir(exist_ok=True,parents=True)
    # Supply the identical public SRA XML under the lookup name used by the lab reader.
    paired=FOLDER/'sra_part_normal.xml'
    if not paired.exists():shutil.copyfile(META/'sra.xml',paired)
    assert hash_file(paired)==hash_file(META/'sra.xml')
    binary=align.RET/'pairs'
    if not (FOLDER/'pairs').exists():shutil.copyfile(binary,FOLDER/'pairs');(FOLDER/'pairs').chmod(0o755)
    assert hash_file(binary)==hash_file(FOLDER/'pairs')
    check=read(R/'investigations/masking/results/unmasked_index.tsv')
    assert len(check)==66 and check.match.all()
    align.DATA=RECORD
    align.TEMP=TEMP
    align.RET=FOLDER
    align.RAW=FOLDER
    align.free=storage
    spec={str(f):hash_file(f) for f in [Path(__file__),Path(align.__file__),binary,
          align.BIN/'fastp',align.BIN/'bowtie2-align-s',*[META/q for q in ['sra.xml','biosample.xml','ena.tsv']]]}
    reg=RECORD/'versions.json'
    if reg.is_file():assert json.loads(reg.read_text())==spec
    else:align.save(reg,spec)
    print(spec,flush=True)


def map_reference(r,trim,folder,assembly,threads):
    # Read split mate files directly from disposable scratch, retaining a separate
    # checkpoint per reference. Both references use precisely the same trimmed bytes.
    align.INDEX=INDEX[assembly]
    run=r.run_accession
    final=FOLDER/f'{run}_{assembly}.parquet'
    meta=RECORD/f'{run}_{assembly}.json'
    if meta.is_file():
        report=json.loads(meta.read_text())
        assert report['hash']==hash_file(final) and report['filtered']==trim['filtered_pairs']
        return report
    local=folder/assembly
    local.mkdir(exist_ok=True)
    for f in trim['hashes']:
        if not (local/f).exists():(local/f).symlink_to(folder/f)
        assert (local/f).resolve()==folder/f and (folder/f).is_file()
    steps=[align.align_chunk(r,tag,local,threads) for tag in trim['pairs']]
    counts={k:sum(d[k] for d in steps) for k in align.METRICS}
    assert counts['all_pairs']==trim['filtered_pairs']
    assert 0<counts['mapq30']<=counts['autosomes']<=counts['proper']<=counts['all_pairs']
    frag=np.concatenate([np.fromfile(local/(tag+'.bin'),dtype=align.FRAG) for tag in trim['pairs']])
    assert len(frag)==counts['autosomes'] and (frag['mapq']>=30).sum()==counts['mapq30']
    assert np.all((frag['ch']>=1)&(frag['ch']<=19)) and np.min(frag['span'])>0
    assert np.all(frag['left']+frag['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[frag['ch']])
    order=np.lexsort(tuple(frag[k] for k in ['fwd_r1','mapq','span','left','ch']))
    x=frag[order]
    fields=['ch','left','span','mapq','fwd_r1']
    table=align.pa.table({k:x[k] for k in fields})
    align.pq.write_table(table,final,compression='zstd',use_dictionary=['ch','span','mapq','fwd_r1'])
    assert align.pq.ParquetFile(final).metadata.num_rows==len(frag)
    report=dict(name=r.public_name,run=run,assembly=assembly,stage=r.stage,rep=r.rep,reference=str(align.INDEX),
              filtered=trim['filtered_pairs'],raw=r.spots,hash=hash_file(final),bytes=final.stat().st_size,
              **counts,steps=steps)
    align.save(meta,report)
    print('complete',run,assembly,counts,flush=True)
    return report


def collect(r,threads):
    run=r.run_accession
    done=RECORD/f'{run}_finished.json'
    if done.exists():
        reports=json.loads(done.read_text())
        assert len(reports)==2 and all(hash_file(FOLDER/f"{run}_{v['assembly']}.parquet")==v['hash'] for v in reports)
        return reports
    folder=align.resolve(run)
    align.log('new normal series',run,r.stage,storage())
    trim=align.trim(r,folder,threads)
    assert trim['route']=='normalized_sra' and trim['total_pairs']==r.spots
    reports=[map_reference(r,trim,folder,k,threads) for k in INDEX]
    assert reports[0]['all_pairs']==reports[1]['all_pairs']==trim['filtered_pairs']
    align.save(done,reports)
    for assembly in INDEX:
        for f in trim['hashes']:(folder/assembly/f).unlink()
        for tag in trim['pairs']:(folder/assembly/(tag+'.bin')).unlink()
    for f in [*trim['hashes'],'fastp.json','fastp.html']:(folder/f).unlink()
    return reports


def main():
    p=ArgumentParser()
    p.add_argument('mark',choices=['H3K4me1','H3K4me3'])
    p.add_argument('--threads',required=True,type=int)
    p.add_argument('--metadata',action='store_true')
    opt=p.parse_args()
    assert 1<=opt.threads<=12 and sys.byteorder=='little'
    setup()
    meta=panel(opt.mark)
    write(meta,RECORD/f'{opt.mark}_metadata.tsv')
    if opt.metadata:return
    rows=[]
    for r in meta.itertuples():
        for v in collect(r,opt.threads):rows.append({k:w for k,w in v.items() if k!='steps'})
    write(pd.DataFrame(rows),RECORD/f'{opt.mark}_samples.tsv')


if __name__=='__main__':main()
