# investigations/polycomb/code/conway_manifest.py
"""Map Conway mouse ESC profiles to experimental roles, controls and NCBI archive objects."""
from conway_geo import *
from collections import Counter
from itertools import chain

ROSTER=TAB/'conway_libraries.tsv'
CELL={'wt':'WT','clone1':'BAP1-KO-clone1','clone2':'BAP1-KO-clone2',
      'vec_wt':'WT-plus-EV','vec_ko':'BAP1-KO-plus-EV','rescued':'BAP1-KO-plus-WT',
      'c91s':'BAP1-KO-plus-C91S','aj':'AEBP2/JARID2-KO','ajb':'AEBP2/JARID2/BAP1-KO',
      'tcf':'TcfKO','tcfb':'TcfBap1KO','pcl':'PclKO','pclb':'PclBap1KO'}
SECOND={'vec_wt':'WT-EV','vec_ko':'Bap1KO-EV','rescued':'Bap1KO-WT','c91s':'Bap1KO-C91S'}
MARKS={'ub':'H2AK119ub1','tri':'H3K27me3','di':'H3K36me2','ac':'H3K27ac'}
CONTRASTS={'EV':('vec_wt','vec_ko'),'rescue':('rescued','c91s'),'clone1':('wt','clone1'),
           'clone2':('wt','clone2'),'AJ':('aj','ajb'),'TCF':('tcf','tcfb'),'PCL':('pcl','pclb')}
BASE_DIR=SCRATCH/'conway'
BASE_DIR.mkdir(exist_ok=True)
READS=2000000
SEED=64863

def expect():
    for c,k in CELL.items():
        higher=c in ['clone1','clone2','vec_ko','c91s','ajb','tcfb','pclb']
        parent='TCF2.2' if c in ['pcl','pclb','tcf','tcfb'] else 'E14'
        background='Pcl1-3' if c in ['pcl','pclb'] else ('Aebp2+Jarid2' if c in ['aj','ajb'] else 'reference')
        group=dict(cell=c,background=background,origin=parent,test_side=higher)
        if c in SECOND:inputs=[('input',k+'-input')]
        elif c in ['wt','clone1','clone2']:
            inputs=[('input',k+'-input.1'),('ac_input',k+('-input..2' if c=='wt' else '-input.2'))]
        elif c in ['aj','ajb']:inputs=[('input',k+'-input')]
        else:inputs=[('input',k+'-Input-S2')]
        for name,title in inputs:
            yield dict(**group,mark=name,rep=1,title=title)
        for key,mark in MARKS.items():
            if key=='di':
                if c not in SECOND:continue
                for j in [1,2]:yield dict(**group,mark=key,rep=j,title=SECOND[c]+'-'+mark+f'-rep{j}')
                continue
            if key=='ac' and c not in ['wt','clone1','clone2']:continue
            cap='H2AK119Ub1' if key=='ub' else mark
            yield dict(**group,mark=key,rep=1,title=k+'-'+(cap if parent=='TCF2.2' else mark))
            if c in SECOND:
                yield dict(**group,mark=key,rep=2,title=SECOND[c]+'-'+cap+'-rep2')

def collect():
    source=read(TAB/'conway_sources.tsv')
    samples=pd.DataFrame(expect())
    assert len(samples)==61 and samples.title.is_unique
    assert samples.title.isin(source.title).all(),list(samples.title[~samples.title.isin(source.title)])
    z=samples.merge(source,on='title',validate='1:1',how='left')
    assert z.gsm.is_unique and z.run_accession.is_unique and z.sample_accession.is_unique
    assert z.library_layout.eq('PAIRED').all() and z.library_source.eq('GENOMIC').all() and z.library_strategy.eq('ChIP-Seq').all()
    assert z.read_count.min()>=READS
    indexed={s.splitlines()[0]:s for s in GEO.read_text().split('^SAMPLE = ')[1:]}
    entries={p.find('.//RUN').get('accession'):p for p in ET.parse(SRC/'sra.xml').iter('EXPERIMENT_PACKAGE')}
    checks=[]
    for r in z.itertuples(index=False):
        s=indexed[r.gsm]
        assert 'Mus musculus' in s and r.title==s.splitlines()[1].split(' = ')[1]
        x=entries[r.run_accession]
        run=x.find('.//RUN')
        assert x.findtext('EXPERIMENT/TITLE')==f'{r.gsm}: {r.title}; Mus musculus; ChIP-Seq'
        assert x.find('EXPERIMENT').get('accession')==r.experiment_accession
        assert x.findtext('.//SAMPLE_NAME/TAXON_ID')=='10090'
        assert x.findtext('./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace="BioSample"]')==r.sample_accession
        assert run.get('alias')==r.gsm+'_r1' and int(run.get('total_spots'))==r.read_count and int(run.get('total_bases'))==r.base_count
        attrs={e.findtext('TAG'):e.findtext('VALUE') for e in x.iter('SAMPLE_ATTRIBUTE')}
        assert attrs['source_name'] in ['mESC','Mouse Embryonic Stem Cells']
        assert attrs['sample type'] in r.title
        if r.mark in MARKS:
            assert attrs['chip antibody'].lower()==MARKS[r.mark].lower()
        else:assert attrs['chip antibody'] in ['missing','Input']
        raw=sorted(f.get('filename') for f in run.iter('SRAFile') if f.get('supertype')=='Original')
        assert len(raw)==2 and raw[0].endswith('.1.fastq.gz') and raw[1]==raw[0][:-11]+'.2.fastq.gz',raw
        f,=[f for f in run.iter('SRAFile') if f.get('semantic_name')=='SRA Normalized']
        url=f.get('url')
        assert url==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{r.run_accession}/{r.run_accession}' and f.get('cluster')=='public'
        assay=next((t.split(' = ')[-1] for t in s.splitlines() if t.startswith('!Sample_description = ')),'')
        checks.append(dict(archive=url,bytes=int(f.get('size')),md5=f.get('md5'),submission=raw[0][:-11],
                        ship_info=assay,antibody=attrs['chip antibody'],tissue=attrs['source_name'],
                        first_submission=r.run_accession.startswith('SRR132')))
    y=pd.concat([z,pd.DataFrame(checks)],axis=1)
    assert y.md5.is_unique
    assert y.loc[y.gsm.eq('GSM4958826'),'submission'].item()=='BAP1-KO-plus-C91S-S2-IN'
    y['input_gsm']=[y.loc[y.cell.eq(t.cell)&y.mark.eq('ac_input' if t.mark in ['ac','ac_input'] else 'input'),'gsm'].item() for t in y.itertuples()]
    stop=y.mark.isin(['input','ac_input'])
    assert (y.loc[stop,'input_gsm']==y.loc[stop,'gsm']).all()
    # Start with control input and two K36 pairs. Leave rescue and additional genotypes as later tests.
    order=['vec_wt','vec_ko','wt','clone1','clone2','rescued','c91s','aj','ajb','tcf','tcfb','pcl','pclb']
    plan={}
    for c in order:
        phase='first' if c in order[:5] else 'rescue' if c in order[5:7] else 'cofactors'
        for mark in ['input','di','ub','tri','ac_input','ac']:
            v=y[y.cell.eq(c)&y.mark.eq(mark)]
            for row in v.itertuples():plan[row.gsm]=(phase,len(plan))
    y['step']=[plan[t][1] for t in y.gsm]
    y['phase']=[plan[t][0] for t in y.gsm]
    y=y.sort_values('step').reset_index(drop=True)
    assert y.step.tolist()==list(range(len(y)))
    print(y[['step','gsm','title','submission','mark','rep','input_gsm','run_accession','read_count','bytes']].to_string(index=False))
    print(y.groupby('phase')[['read_count','bytes']].sum().to_string())
    print('Every sample title+type and role checked. Input notes follow.')
    print(y[y.mark.isin(['input','ac_input'])][['title','ship_info']].to_string(index=False))
    write(y,ROSTER)
    write(pd.DataFrame([dict(contrast=k,first=a,second=b) for k,(a,b) in CONTRASTS.items()]),TAB/'conway_pairs.tsv')
if __name__=='__main__':collect()
