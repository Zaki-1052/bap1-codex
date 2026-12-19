# reviews/age_transfer/recount.py
"""Independent, same-CpG recount of two age series from archived integer counts."""
from pathlib import Path
from zipfile import ZipFile
from itertools import product
import hashlib
import json
import os
import platform

import numpy as np
import pandas as pd
import pyarrow as pa
import openpyxl
import scipy
from scipy.stats import t

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
OUT=Path(__file__).resolve().parent
I=OUT.parents[1]/'investigations'
G=I/'granule_dna/results'
W=Path(os.environ['WORK'])
RULES=['main','r1','r2','lane1','lane2']
SCREENS=['11','12','21','22']
LEVELS=[['P7','BS'],['P7','OxBS'],['P21','BS'],['P21','OxBS']]
FIELDS=['T','M','H','untyped','M_minus_H']


def sha(file):
    with file.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def check(file,expected=None):
    code=sha(file)
    if expected is not None:
        assert code==expected
    print(file,code)
    return file


def tsv(file):
    return pd.read_csv(check(file),sep='\t')


def metadata():
    runs=tsv(G/'runs.tsv')
    raw=tsv(G/'raw_inputs_all.tsv')
    blocks=tsv(G/'all_ranges.tsv')
    assert len(raw)==len(blocks)==155
    merged=raw.merge(blocks,on=list(blocks),validate='1:1')
    assert len(merged)==len(raw)
    meta=tsv(G/'metadata.tsv').set_index('file')
    f=W/'downloads/granule_dna/GSE329502.soft'
    txt=check(f,meta.loc[f.name,'sha256']).read_text()
    entries=txt.split('^SAMPLE = ')[1:]
    assert len(entries)==4
    total=events=0
    for s,elem in enumerate(entries):
        gsm=elem.splitlines()[0]
        age,channel=LEVELS[s]
        treatment='bisulfite-only' if channel=='BS' else 'oxidation+bisulfite'
        assert 'age: '+age+'\n' in elem and 'treatment: '+treatment+'\n' in elem
        assert 'P5-P7' in elem and 'P21 mice' in elem and 'anti-NeuroD1' in elem
        assert 'two parallel reactions for each biological sample' in elem
        use=runs[runs.gsm==gsm]
        assert len(use)==2
        for row in use.itertuples():
            assert row.stage==age and row.channel==channel and row.treatment==treatment
            assert row.spots==row.read_count and row.base_count==302*row.spots
            group=merged[merged.run==row.run].sort_values('first')
            assert group['first'].iloc[0]==1 and group['last'].iloc[-1]==row.spots
            np.testing.assert_array_equal(group['first'].values[1:],group['last'].values[:-1]+1)
            assert (group.pairs==group['last']-group['first']+1).all()
            for block in group.itertuples():
                assert (block.stage,block.chemical,block.sample)==(age,channel,gsm)
                loc=W/'retained/granule_dna/blocks'/row.run/str(block.first)/'receipt.json'
                assert sha(loc)==block.receipt
                source=json.loads(loc.read_text())
                assert source['spec']['run']==row.run
                assert source['spec']['first']==block.first and source['spec']['last']==block.last
                assert sum(source['events'].values())==block.events
            events+=group.events.sum()
            total+=group.pairs.sum()
            print(gsm,age,channel,row.run,len(group),row.spots)
    print('spots',total,'events',events)


def design(panel):
    # Six directional predictors and a constant. Work directly from the
    # original assay columns, standardizing each single-orientation profile.
    def sheet(pmid,name,skip,n,cols):
        f,=(W/'downloads/sequence').glob(f'PMC{pmid}_*MOESM4_ESM.xlsx')
        d=pd.read_excel(check(f),sheet_name=name,header=None,skiprows=skip,nrows=n,usecols=cols)
        d[0]=d[0].str.replace(' ','',regex=False)
        assert d[0].nunique()==n
        return d.set_index(0)
    ab=sheet(7335073,'Activity data',4,4096,'A:E')
    ox=sheet(8786823,'Tabelle1',4,256,'A:E')
    dm=sheet(7381644,'6c',3,256,'A:B')
    rank=['<0.4','0.4-0.6','0.6-0.8','0.8-1','>1']
    keys=[''.join(k[:3])+'CG'+''.join(k[3:]) for k in product('ACGT',repeat=6)]
    rc=[k.translate(str.maketrans('ACGT','TGCA'))[::-1] for k in keys]
    assert (ab.index==ab[3].str.replace(' ','',regex=False)).all()
    core=[k[1:-1] for k in keys]
    tm=((ox[1]/ox[1].mean()+ox[3]/ox[3].mean())/2).loc[core]
    d1=dm[1].apply(rank.index).loc[core]
    v=np.column_stack([np.log(ab.loc[keys,[1,4]].values),np.log(tm),d1])
    v=(v-v.mean(0))/v.std(0)
    scores=v-v[pd.Index(keys).get_indexer(rc)]
    np.testing.assert_allclose(scores[pd.Index(keys).get_indexer(rc)],-scores)
    d=panel.code.values
    q=panel['shift'].values
    assert min(d.min(),q.min())>=0 and max(d.max(),q.max())<4096
    words=pd.read_parquet(check(I/'evoc_strands/results/context.parquet'),columns=['chrom','start','word'],use_threads=False)
    assert words.chrom.equals(panel.chrom) and (words.start==panel.pos0).all()
    np.testing.assert_array_equal(np.array(keys)[d],words.word)
    return np.column_stack([np.ones(len(d)),scores[d],scores[q][:,[0,2]]])


def external(panel):
    info=tsv(G/'counts_all.tsv').set_index('chrom')
    qc=tsv(G/'support_all.tsv').set_index(['chrom','stage','chem','rule'])
    out={rule:np.zeros((len(panel),4,2,2),dtype='i4') for rule in RULES}
    found=np.zeros(len(panel),bool)
    for chrom,series in info.iterrows():
        f=W/'retained/granule_dna/panels/all'/(chrom+'.npz')
        with np.load(check(f,series.sha256)) as data:
            assert data['levels'].tolist()==LEVELS
            names=data['rules'].tolist()
            ix=panel.index[panel.chrom==chrom].to_numpy()
            gr=pd.Index(data['site'])
            assert gr.is_unique and len(gr)==series.sites
            loc=gr.get_indexer(panel.loc[ix,'pos0'])
            use=loc>=0
            found[ix[use]]=True
            counts=data['counts']
            for k in RULES:
                a=counts[names.index(k)].astype('i4')
                for j,(age,chem) in enumerate(LEVELS):
                    row=qc.loc[(chrom,age,chem,k)]
                    assert a[:,j].sum()==row.unique_calls
                    assert a[:,j,:,1].sum()==row.retained
                    np.testing.assert_array_equal(a[:,j].sum((0,2)),[row.plus,row.minus])
                out[k][ix[use]]=a[loc[use]]
    np.testing.assert_array_equal(found,panel[['gain'+s for s in SCREENS]+['loss'+s for s in SCREENS]].any(axis=1))
    return out


def local():
    lib=tsv(I/'acquisition/results/libraries.tsv')
    path=I/'evoc_strands/input/evoc_strands.zip'
    with ZipFile(check(path)) as z:
        rec=json.loads(z.read('manifest.json'))
        assert rec['fields']==['num_mc','num_hmc','num_modc','num_c','num_total']
        assert rec['layout']=='site, strand (+ then -), field, C order'
        data={}
        for row in lib.itertuples():
            key=row.sample_id
            suffix=int(key[-1]) if row.stage=='P12' else row.batch
            name=(row.stage,row.condition,suffix)
            a=np.frombuffer(z.read(key+'.bin'),'<u2').reshape(-1,2,5).astype('i4')
            data.setdefault(name,[]).append((row.sex,a))
    assert len(data)==8
    out={}
    all_depth=[]
    for name,pairs in data.items():
        assert sorted(k for k,v in pairs)==['female','male']
        per=[]
        for _,v in pairs:
            n=v[:,:,2]+v[:,:,3]
            all_depth.append(n.min(1))
            # Noncovered sites cannot pass the common mask.
            pct=np.divide(100.*v[:,:,[2,0,1]],n[:,:,None],where=n[:,:,None]>0,
                          out=np.full((*n.shape,3),np.nan))
            per.append(pct[:,0]-pct[:,1])
        out[name]=np.mean(per,axis=0)
    return out,np.minimum.reduce(all_depth)


def ext_gaps(a):
    n=a.sum(3)
    pct=np.divide(100.*a[:,:,:,1],n,where=n>0,out=np.full(n.shape,np.nan))
    return pct[:,:,0]-pct[:,:,1],n.min((1,2))


def slopes(ch,x,y,rule):
    if rule!='slope':
        u=np.sign(x[:,1,None])*y
        sums=np.stack([u[ch==k].sum(0) for k in range(1,20)])
        den=np.bincount(ch,minlength=20)
        return (u.sum(0)-np.vstack([np.zeros(u.shape[1]),sums]))/(len(u)-den[:,None])
    # Solve the block sufficient statistics. y includes each raw channel
    # separately. Chemical and developmental contrasts are formed later.
    m=np.column_stack([x,y])
    b=np.stack([x[ch==j].T@m[ch==j] for j in range(1,20)])
    z=np.concatenate([b.sum(0,keepdims=True),b.sum(0)-b])
    assert np.linalg.cond(z[:,:,:7]).max()<1.e4
    coef=np.linalg.solve(z[:,:,:7],z[:,:,7:])[:,1]
    # Direct residualization verifies the full-sample coefficient.
    q,_=np.linalg.qr(np.delete(x,1,axis=1))
    a=x[:,1]-q@(q.T@x[:,1])
    np.testing.assert_allclose(coef[0],a@y/(a@a),atol=1e-8)
    return coef


def contrasts(coeff):
    # H = BS - OxBS. Thus in the external study M - H = 2 OxBS - BS.
    vals={}
    for i,k in [(0,'Laas_P7'),(2,'Laas_P21')]:
        bs,ox=coeff[:,i:i+2].T
        vals[k]=np.column_stack([bs,ox,bs-ox,np.zeros(len(bs)),2*ox-bs])
    for i,k in [(4,'evoC_P12'),(7,'evoC_adult'),(10,'adult_mutant')]:
        total,m,h=coeff[:,i:i+3].T
        vals[k]=np.column_stack([total,m,h,total-m-h,m-h])
    vals['Laas_age']=vals['Laas_P21']-vals['Laas_P7']
    vals['evoC_age']=vals['evoC_adult']-vals['evoC_P12']
    vals['age_difference']=vals['Laas_age']-vals['evoC_age']
    vals['adult_effect']=vals['adult_mutant']-vals['evoC_adult']
    return vals


def run():
    print(platform.python_version(),np.__version__,pd.__version__,openpyxl.__version__,pa.__version__,scipy.__version__)
    metadata()
    panel=pd.read_parquet(check(I/'direction/results/em_panel.parquet'),use_threads=False)
    labels=tsv(I/'em_strands/results/reference_labels.tsv.gz')
    sites=tsv(I/'evoc_strands/extract/sites.tsv.gz')
    assert sites.equals(labels[['chrom','base']]) and (panel.chrom==sites.chrom).all()
    assert (panel.pos0==sites.base-1).all() and (panel['tail']==labels['tail']).all()
    assert panel.index.equals(pd.RangeIndex(len(panel)))
    chrom=panel.chrom.str[3:].astype(int).values
    X=design(panel)
    lab,lab_depth=local()
    channels={k:ext_gaps(a) for k,a in external(panel).items()}
    tests=[('combined',rule,'main',depth,['main']) for rule,depth in product(['slope','strong','aligned'],[1,2,3])]
    tests.append(('tail','slope','main',1,['main']))
    for key,variants in [('mate',['r1','r2']),('lane',['lane1','lane2'])]:
        for method in ['main',*variants]:
            tests.append((key,'slope',method,1,['main',*variants]))
    all_rows=[]
    assignments=[]
    for selection,rule,method,depth,need in tests:
        complete=(np.minimum.reduce([lab_depth,*[channels[h][1] for h in need]])>=depth)
        if rule=='strong':
            complete &= abs(X[:,1])>=2
        if rule=='aligned':
            complete &= (abs(X[:,1])>=1)&(np.sign(X[:,1])*X[:,3]>=.5)
        if selection=='tail':
            complete &= panel['tail'].values
        details=dict(selection=selection,rule=rule,method=method,minimum=depth)
        by_screen=[]
        for s in SCREENS:
            e,a=map(int,s)
            p12=(labels[f'total{e-1}']+labels[f'total{e+1}'])/2
            adult=(labels[f'total{a+7}']+labels[f'total{a+9}'])/2
            screen=(labels.wide & (adult-p12>=20)).values
            np.testing.assert_array_equal(screen,panel['gain'+s])
            loc=np.flatnonzero(screen & complete)
            bg=int((~panel['tail'].values[loc]).sum())
            eligibility=len(loc)-np.bincount(chrom[loc]).max()
            assert eligibility>=(200 if rule=='slope' else 100)
            y=np.column_stack([channels[method][0][loc],lab['P12','control',3-e][loc],
                               lab['adult','control',3-a][loc],lab['adult','mutant',3-a][loc]])
            assert np.isfinite(y).all()
            b=contrasts(slopes(chrom[loc],X[loc],y,rule))
            by_screen.append(b)
            assignments.append(dict(**details,screen=s,n=len(loc),background_only=bg,
                min_after_omission=eligibility,Laas=b['Laas_age'][0,4],evoC=b['evoC_age'][0,4],
                difference=b['age_difference'][0,4]))
        for effect in b:
            estimates=np.stack([item[effect] for item in by_screen])
            avg=estimates.mean(0)
            hw=t.ppf(.975,18)*np.sqrt((18/19)*np.sum((avg[1:]-avg[1:].mean(0))**2,axis=0))
            for j,k in enumerate(FIELDS):
                all_rows.append(dict(**details,effect=effect,field=k,estimate=avg[0,j],
                    lo=avg[0,j]-hw[j],hi=avg[0,j]+hw[j],
                    **{'s'+s:z for s,z in zip(SCREENS,estimates[:,0,j])}))
    summary=pd.DataFrame(all_rows)
    coverage=pd.DataFrame(assignments)
    base=tsv(G/'shared_ages.tsv').query("group=='gain'")
    index=['minimum','rule','effect','field']
    cols=['estimate','lo','hi',*['s'+s for s in SCREENS]]
    old=base.set_index(index)[cols].sort_index()
    current=summary.query("selection=='combined'").set_index(index)[cols].sort_index()
    assert old.index.equals(current.index)
    delta=np.max(abs(old.to_numpy()-current.to_numpy()))
    assert delta<1.e-8
    c=tsv(G/'shared_ages_coverage.tsv').query("group=='gain'")
    ix=['minimum','rule','screen']
    coverage['screen']=coverage.screen.astype(int)
    assert c.set_index(ix).n.sort_index().equals(coverage.query("selection=='combined'").set_index(ix).n.sort_index())
    print(len(old),'estimates and intervals, all screen estimates, max error',delta)
    print(coverage.groupby(['selection','rule','method','minimum'])[['n','background_only']].agg(['min','max']).to_string())
    print(summary.query("field=='M_minus_H' and effect in ['Laas_age','evoC_age','age_difference']").round(4).to_string(index=False))
    print(summary.query("selection=='combined' and minimum==1 and rule=='slope'").pivot(index='effect',columns='field',values='estimate').to_string())
    summary.to_csv(OUT/'recount.tsv',sep='\t',index=False,float_format='%.12g')
    coverage.to_csv(OUT/'coverage.tsv',sep='\t',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
