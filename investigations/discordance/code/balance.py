# investigations/discordance/code/balance.py
"""Held-date comparison of the discordant chromatin responses."""
from profiles import *
from weight import equalize
from itertools import combinations, permutations
from concurrent.futures import ThreadPoolExecutor
import sys,subprocess

GROUPS=['neither','U','A','both']
PRIMARY=['main','distal','full','strict','one_peak']
DIR=BIG/'balance'

def rotations(meta):
    ds={}
    for m in ['ub','ac']:
        ds[m]=sorted(meta.loc[(meta.stage=='adult')&(meta.mark==m),'collection'].unique())
    joint,=set(ds['ub'])&set(ds['ac'])
    keys=read(TAB/'splits.tsv').set_index(['ub_sel','ac_sel']).split
    out=[]
    for ub in permutations(ds['ub']):
        if ub[1]<ub[0]:continue
        for ac in permutations(ds['ac']):
            if (ub[-2]==joint)!=(ac[-2]==joint) or (ub[-1]==joint)!=(ac[-1]==joint):continue
            idx=keys.loc['|'.join(ub[:2]),ac[0]]
            out.append((idx,ub[-2],ac[-2],ub[-1],ac[-1]))
    assert len(out)==24
    return pd.DataFrame(out,columns=['split','cal_ub','cal_ac','test_ub','test_ac'])

def input_marks(zone,rows,meta):
    arr=get_marks(zone).loc[rows]
    prof={}
    for mark,mm in meta[meta.main].groupby('arm'):
        f=arr[mm.index].to_numpy(float)
        if mm.kind.iloc[0]=='count':
            # Library-scaled and offset only for per-peak log and balance.
            f+=(.5)
            f*=1e6/mm.lib.to_numpy()
            offset=0
        else:offset=.05
        idx=mm['gt'].eq('ctrl').to_numpy()
        levels=[np.log2(f[:,h].mean(axis=1)+offset) for h in [idx,~idx]]
        prof[mark+'_C']=levels[0]
        prof[mark+'_D']=levels[1]-levels[0]
        if mark in ['adult_ac','adult_ub']:
            for day in mm.collection.unique():
                flag=mm.collection.eq(day).to_numpy()
                prof[mark+'_'+day+'_C']=np.log2(f[:,flag&idx].mean(1))
                prof[mark+'_'+day+'_D']=np.log2(f[:,flag&~idx].mean(1))-prof[mark+'_'+day+'_C']
    return pd.DataFrame(prof,index=rows)

def static(reg,mark,dna,fold,full=False):
    cov=pd.DataFrame(index=reg.index)
    cov['logwidth']=np.log(reg.width)
    cov['prom']=reg.prom.astype(float)
    cov['island']=reg.island.astype(float)
    cov['active25']=np.log1p(reg.active25)
    cov['atac']=np.log1p(reg.n_atac)
    zones=['full'] if full else ['core','mid','outer']
    for z in zones:
        y=dna[z]
        cov[z+'_cpg']=np.log1p(y.nref)
        cov[z+'_gc']=(y.nG+y.nC)/y.width
        cov[z+'_coverage']=y.nCG/y.nref
        cov[z+'_visible']=y.readable/y.width
        for age,base in [('p',0),('a',8)]:
            for k in ['T','H']:
                f=y[[k+str(base+fold),k+str(base+fold+2)]].mean(axis=1)
                cov[z+age+k]=f
                if k=='T':cov[z+age+k+'2']=f*f
    for z in (['full'] if full else ['core','outer']):
        for mk in ['adult_atac','adult_k4','adult_k27','adult_k36me2']:
            cov[z+'_'+mk]=mark[z][mk+'_C']
    for k in ['P12_ac_C','P12_ub_C','P12_k27_C']:
        cov[k]=mark['full'][k]
    return cov

def data_design(rot,mark,dna,reg):
    r=rot
    z='full'
    base={}
    reserve={}
    for m in ['ub','ac']:
        c=getattr(r,'cal_'+m)
        v=getattr(r,'test_'+m)
        for key in MAIN:
            if key in ['outer','full']:
                base[key+'_'+m]=mark[key][f'adult_{m}_{c}_C']
            for h in ['C','D']:
                reserve[key+'_'+m+'_'+h]=mark[key][f'adult_{m}_{v}_{h}']
                reserve[key+'_'+m+'_cal_'+h]=mark[key][f'adult_{m}_{c}_{h}']
    return pd.DataFrame(base,index=reg.index),pd.DataFrame(reserve,index=reg.index)

def run_one(mask,spec):
    reg,ok,sel,_=load()
    meta=assay_meta()
    rot=rotations(meta)
    reg=reg.loc[ok[mask]]
    sel=sel.loc[sel.ref.isin(reg.index)&sel[spec].isin(GROUPS)]
    assert np.array_equal(reg.ref,reg.index)
    mark={z:input_marks(z,reg.index,meta) for z in MAIN}
    dna={z:dna_table(z).loc[reg.index] for z in MAIN}
    results=[]
    diagnostics=[]
    base_terms=[]
    for fold in [0,1]:
        x0=static(reg,mark,dna,fold,mask=='full')
        ext=['core','mid','outer'] if mask!='full' else ['full']
        extra=pd.concat([mark[z][['adult_atac_D','adult_k27_D','adult_k4_D','adult_k36me2_D']].add_prefix(z+'_') for z in ext],axis=1)
        for i,r in enumerate(rot.itertuples()):
            start,probe=data_design(r,mark,dna,reg)
            if mask=='full':start=start[['full_ac','full_ub']]
            d=sel.loc[sel.split.eq(r.split),['ref',spec]].set_index('ref')
            assert d.index.is_unique
            groups=d[spec].to_numpy()
            assert set(groups)==set(GROUPS)
            terms=pd.concat([x0,start],axis=1)
            models={'raw':None,'control':terms}
            if mask in ['main','distal']:
                models['other_response']=pd.concat([terms,extra],axis=1)
            for mod,cov in models.items():
                gid=dict(mask=mask,spec=spec,model=mod,rot=i,fold=fold)
                if cov is None:
                    wgt=1/d.groupby(spec)[spec].transform('size').to_numpy()
                    mis,it=np.zeros(1),0
                else:
                    xx=cov.loc[d.index].to_numpy('f8')
                    wgt,mis,it=equalize(xx,groups)
                    base_terms.append(pd.DataFrame(dict(term=cov.columns,max_gap=mis,**gid)))
                for l in GROUPS:
                    ix=groups==l
                    ww=wgt[ix]
                    assert abs(ww.sum()-1)<1e-7 and np.min(ww)>=0
                    rows=d.index.to_numpy()[ix]
                    diagnostics.append(dict(**gid,group=l,n=len(rows),ess=1/np.sum(ww*ww),peak_weight=ww.max(),
                                      max_mismatch=mis.max(),iterations=it,
                                      **dict(zip(probe,ww@probe.loc[rows].to_numpy()))))
                    results.append(pd.DataFrame(dict(**gid,group=l,row=rows,w=ww)))
    tag=mask+'_'+spec
    stat=pd.DataFrame(diagnostics)
    print(tag,stat.groupby(['model','group'])[['n','ess','peak_weight','max_mismatch']].agg(['min','median','max']).round(3).to_string())
    stat.to_parquet(DIR/f'{tag}_checks.parquet',compression='zstd',index=False)
    pd.concat(results,ignore_index=True).to_parquet(DIR/f'{tag}_w.parquet',compression='zstd',index=False)
    pd.concat(base_terms,ignore_index=True).to_parquet(DIR/f'{tag}_terms.parquet',compression='zstd',index=False)

def launch(pair):
    subprocess.run([sys.executable,'-u',__file__,*pair],check=True)
def main():
    write(rotations(assay_meta()),TAB/'rotations.tsv')
    jobs=list(product(PRIMARY,['group','rank']))
    with ThreadPoolExecutor(4) as pool:list(pool.map(launch,jobs))
    for label in ['checks','w','terms']:
        y=pd.concat([pd.read_parquet(DIR/f'{m}_{s}_{label}.parquet',use_threads=False) for m,s in jobs],ignore_index=True)
        y.to_parquet(TAB/f'balance_{label}.parquet',index=False,compression='zstd')
        print(label,len(y))

if __name__=='__main__':
    DIR.mkdir(exist_ok=True)
    if len(sys.argv)>1:run_one(*sys.argv[1:])
    else:main()
