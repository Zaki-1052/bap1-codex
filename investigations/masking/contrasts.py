# investigations/masking/contrasts.py
"""Count raw fragments on the fixed response panel identically for each genome index."""
from common import *
import json,sys
from argparse import ArgumentParser
from time import monotonic
import pyarrow.parquet as pq
HERE=Path(__file__).resolve().parent
RESULT=HERE/'results'
CACHE=W/'retained/masking/windows'
AC=R/'investigations/acquisition'
META=R/'investigations/fragments/results'
BASE=AC/'results/windows.parquet'
sys.path.insert(0,str(AC))
import midpoints

GROUPS={'ac_2':[56,62,55,61],'ub_3':[68,75,67,74,63,69],'ub_6':[68,75,67,74,66,73,65,72,64,70,63,69],
        'normal':[90,89,88,87]}
FIRST={'lab':[56,62,55,61,68,67,74,63,69,73,65,72,64,70,90,89,88,87],
       'full':[56,62,55,61,68,74,90,89,88]}
RULES=['unique','q30','short','nucleosomal','long']
BANDS=['central','near','flank']


def definition(num,index):
    if num>=87:
        name='SRR303396'+str(num)
        folder=AC/'results/normal'
        meta=read(folder/'H3K4me3_metadata.tsv').set_index('run_accession').loc[name]
        path=W/'retained/acquisition/normal'/(name+'_'+index+'.parquet')
        proof=json.loads((folder/(name+'_'+index+'.json')).read_text())
        assert proof['assembly']==index and proof['run']==name and proof['name']==meta.public_name
        assert proof['stage']==meta.stage and proof['rep']==meta.rep and proof['raw']==meta.spots
        sig=proof['hash']
        condition=meta.stage
        group='H3K4me3_normal'
        mate=folder/(name+'_trim.json')
    else:
        name='SRR371015'+str(num)
        meta=read(META/'public_metadata.tsv').set_index('run_accession').loc[name]
        folder=META if index=='lab' else RESULT/'full'
        path=W/('retained/fragments' if index=='lab' else 'retained/masking/fragments')/(name+'.parquet')
        proof=json.loads((folder/(name+'_complete.json')).read_text())
        assert proof['accession']==name and proof['label']==meta.public_name and proof['raw_pairs']==meta.spots
        sig=proof['sha256']
        group,condition=meta.xml_title.rsplit('_',1)
        assert group in ['H3K27ac_late','H2AK119ub_late']
        assert condition in ['control','mutant']
        mate=folder/(name+'_trim.json')
        if index=='full':
            m=json.loads((folder/(name+'_mates.json')).read_text())
            orig=json.loads((META/(name+'_trim.json')).read_text())
            assert m['perfect_filtered_match'] and m['paired']==meta.spots
            assert json.loads(mate.read_text())['hashes']==orig['hashes']
    return dict(run=name,number=num,assay=group,condition=condition,index=index,source=sig,path=str(path),
          raw=int(meta.spots),label=meta.public_name,autosomes=proof['autosomes'],mapq30=proof['mapq30'],
          after=proof['all_pairs'],trim=hash_file(mate))


def count(meta,sites):
    src=Path(meta['path'])
    assert hash_file(src)==meta['source']
    df=pd.read_parquet(src,columns=['ch','left','span','mapq'],use_threads=False)
    assert len(df)==meta['autosomes'] and (df.mapq>=30).sum()==meta['mapq30']
    assert df.ch.is_monotonic_increasing
    prev=np.searchsorted(df.ch,np.arange(1,21))
    sums={k:0 for k in midpoints.QC}
    data=np.full((len(sites),3,len(RULES)),-1,dtype='i4')
    for j,c in enumerate(AUTO):
        z=df.iloc[prev[j]:prev[j+1]]
        assert z.ch.eq(j+1).all()
        b=midpoints.one_chromosome(z,c)
        for k in sums:sums[k]+=int(b[k].sum())
        prefix=np.r_[np.zeros((1,len(RULES)),dtype='i8'),
              np.cumsum(np.stack([b[k] for k in RULES],axis=1),axis=0,dtype='i8')]
        i=np.flatnonzero(sites.chrom.eq(c))
        a=sites.start.to_numpy()[i]//250
        assert a.min()>=7 and a.max()+9<len(prefix)
        data[i,0]=prefix[a+2]-prefix[a]
        data[i,1]=prefix[a+3]-prefix[a-1]
        data[i,2]=prefix[a+9]-prefix[a-7]-data[i,1]
        if j in [0,18]:
            # Direct counts from sorted alignments using an independent
            # duplicate test at observed high-signal and edge coordinates.
            u=z[z.mapq>=30].drop_duplicates(['left','span'],keep='first')
            y=u.left.to_numpy('i8')+(u.span.to_numpy('i8')-1)//2
            assert len(u)==b['unique'].sum()
            for k in [0,len(i)-1,np.argmax(data[i,1,0])]:
                center=a[k]*250+250
                check=np.array([((y>=center-h)&(y<center+h)).sum() for h in [250,500,2000]])
                check[2]-=check[1]
                np.testing.assert_array_equal(data[i[k],:,0],check)
    assert data.min()>=0 and np.array_equal(data[:,:,0],data[:,:,2:].sum(2))
    assert sums['proper']==len(df) and sums['q30']==meta['mapq30']
    return data,sums


def collect(num,index,sites):
    name=str(num)+'_'+index
    dest=CACHE/(name+'.npz')
    receipt=CACHE/(name+'.json')
    item=definition(num,index)
    dep=dict(basis=hash_file(BASE),helper=hash_file(Path(midpoints.__file__)),script=hash_file(Path(__file__)),**item)
    if receipt.exists():
        check=json.loads(receipt.read_text())
        assert dep==check['inputs'] and hash_file(dest)==check['hash']
        return check
    z,counts=count(item,sites)
    np.savez_compressed(dest,frame=z,rules=RULES,bands=BANDS,totals=[counts[k] for k in RULES])
    with np.load(dest) as f:np.testing.assert_array_equal(f['frame'],z)
    info=dict(inputs=dep,totals=counts,hash=hash_file(dest),size=dest.stat().st_size)
    tmp=receipt.with_suffix('.new')
    tmp.write_text(json.dumps(info,indent=2));tmp.replace(receipt)
    return info


def run(tag):
    CACHE.mkdir(exist_ok=True,parents=True)
    sites=pd.read_parquet(BASE,columns=['chrom','start'],use_threads=False)
    assert len(sites)==131550 and not sites.duplicated().any() and (sites.start%500==0).all()
    data=[]
    for index in ['lab','full']:
        if tag=='ub_6' and index=='full':continue
        chosen=FIRST[index] if tag=='start' else GROUPS[tag]
        for num in chosen:
            t=monotonic()
            rec=collect(num,index,sites)
            data.append(dict(**rec['inputs'],**rec['totals'],hash=rec['hash'],bytes=rec['size']))
            print(num,index,rec['totals'],round(monotonic()-t,1),flush=True)
    write(pd.DataFrame(data),RESULT/f'paired_counts_{tag}.tsv')


if __name__=='__main__':
    opt=ArgumentParser()
    opt.add_argument('tag',choices=['start',*GROUPS])
    run(opt.parse_args().tag)
