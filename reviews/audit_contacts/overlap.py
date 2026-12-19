# reviews/audit_contacts/overlap.py
"""Recount archived panels with the correct query/background unit and test alternative sampling spaces."""
from pathlib import Path
from hashlib import file_digest
import os,sys
import numpy as np
import pandas as pd
import bioframe as bf

lab=Path(os.environ.get('LAB_RS','/data2/rs_256'))
workdir=lab/'workdir'
runs=workdir/'overlap/runs'
paper=lab/'hic/cool/paper'
loop=lab/'hic/cool/diffhic/diffhic_troubleshoot/results/diffhic_3x3_loops_adult.tsv'
f1=paper/'Figure1_domain_remodeling/results'
f2=paper/'Figure2_active_cis_loops/results'
dirs={'1C':runs/'261206_TAD_chr1chr2_fix/beds','2E':runs/'261101_HM_in_loops/beds',
      'compartment':runs/'261026_loops_diffhic3x3/beds'}
cols=['chrom','start','end']
chroms=['chr'+str(i) for i in range(1,20)]
manifest={}
def source(path):
    if path not in manifest:
        with path.open('rb') as h: manifest[path]=file_digest(h,'sha256').hexdigest()
    return path

def bed(path):
    x=pd.read_table(source(path),header=None,names=cols,usecols=range(3))
    x=x.loc[x.chrom.isin(chroms)].reset_index(drop=True)
    assert x.start.ge(0).all() and x.end.gt(x.start).all()
    return x
def hit(a,b):
    """Half-open BED overlap with any target. Keep query rows intact."""
    h=np.zeros(len(a),dtype=bool)
    for chrom,idx in a.groupby('chrom').indices.items():
        v=b[b.chrom.eq(chrom)]
        h[idx]=(np.searchsorted(np.sort(v.start),a.end.to_numpy()[idx],side='left') >
                np.searchsorted(np.sort(v.end),a.start.to_numpy()[idx],side='right'))
    return h
def merged(x):
    return bf.merge(x[cols],min_dist=0)[cols]

def within(x,space):
    """space already merged. Each query must fit inside a single interval."""
    y=bf.overlap(x[cols],space[cols],how='inner',return_index=True)
    idx=y.loc[y.start.ge(y.start_)&y.end.le(y.end_),'index']
    return np.isin(np.arange(len(x)),idx)

def placements(space,w):
    # Integer starts placing a width w wholly inside some disjoint component.
    lengths=np.sort((space.end-space.start).to_numpy())
    i=np.searchsorted(lengths,w)
    trailing=np.r_[lengths[::-1].cumsum()[::-1],0]
    return trailing[i]-(w-1)*(len(lengths)-i)

def test_placements():
    # Independent enumeration including exact widths, gap-spanning and multi-hit cases.
    space=pd.DataFrame([['chr1',1,21],['chr1',24,29]],columns=cols)
    targets=pd.DataFrame([['chr1',6,9],['chr1',11,15],['chr1',18,26]],columns=cols)
    w=np.arange(1,23)
    s=set(range(1,21))|set(range(24,29))
    t=set(range(6,9))|set(range(11,15))|set(range(18,26))
    for z,allowed in [(space,s),(bf.subtract(space,targets),s-t)]:
        count=[sum(set(range(i,i+k))<=allowed for i in range(30)) for k in w]
        np.testing.assert_array_equal(placements(z,w),count)

mask=bed(workdir/'Func_annotation_v2/mm10_permutation_mask.bed')
cache={}
def load(panel,name):
    file=dirs[panel]/(name+'.bed')
    if file not in cache:
        x=bed(file)
        cache[file]=x if name.startswith('TAD_') else x.loc[~hit(x,mask)].reset_index(drop=True)
    return cache[file]

def keyset(x):return set(x[cols].itertuples(index=False,name=None))

# All rows within a chromosome stay together. This is a spatial sensitivity analysis
# over measured effects, not a test based on independent mutant animals.
boot=np.random.default_rng(8322).multinomial(19,np.ones(19)/19,10000)
def interval(x):
    return x.groupby('chrom').sum(numeric_only=True).reindex(chroms,fill_value=0).to_numpy()

def summary(name,target,analysis,A,B,m):
    assert len(A)==len(m)
    j=hit(A,B)
    q=np.asarray(m,dtype=bool)
    tab=interval(A[['chrom']].assign(yes=(q&j).astype(int),group=q.astype(int),other=(~q&j).astype(int),rest=(~q).astype(int)))
    a,n,c,d=tab.sum(axis=0)
    def logor(a,n,c,d):
        return np.log2((a+.5)*(d-c+.5)/((n-a+.5)*(c+.5)))
    est=logor(a,n,c,d)
    low,high=np.quantile(logor(*(boot@tab).T),[.025,.975])
    return dict(query=name,target=target,unit=analysis,hits=a,n=n,others=c,n_other=d,
                log2OR=est,low=low,high=high)

def main(out):
    out.mkdir(exist_ok=False)
    print(sys.version,pd.__version__,np.__version__,bf.__version__)
    test_placements()
    marklist=['K27ac','K27me3','K119ub','ATAC']
    targets=['loops_up','loops_down','loops_invariant']
    states=['PC1_up','PC1_down','A_cmpt','B_cmpt']
    tads=['TAD_up','TAD_down']
    pool=merged(pd.concat([load('2E',mk+'_consensus') for mk in marklist],ignore_index=True))
    print('pooled intervals',len(pool),'bp',sum(pool.end-pool.start))
    print('checking target equivalence')
    all_loops=pd.read_table(source(loop))
    coords=['chr1','start1','end1','chr2','start2','end2']
    assert not all_loops.duplicated(coords).any() and all_loops.chr1.eq(all_loops.chr2).all()
    assert len(all_loops)==38053
    strings={'up_in_mutant':'loops_up','down_in_mutant':'loops_down','non_significant':'loops_invariant'}
    arms=pd.concat([all_loops[['chr'+k,'start'+k,'end'+k,'direction','loop_id']].set_axis(cols+['direction','loop_id'],axis=1) for k in ['1','2']],ignore_index=True)
    arms.direction=arms.direction.map(strings)
    for t in [*targets,'loops_all']:
        f=bed(dirs['compartment']/(t+'.bed'))
        v=arms if t=='loops_all' else arms[arms.direction.eq(t)]
        print(t,len(v),'anchor instances',len(keyset(v)),'unique coordinates',len(merged(v)),'merged',len(f),'staged',len(keyset(f)^keyset(merged(v))),'coordinate mismatches')
        if t in targets:
            assert keyset(load('2E',t))==keyset(load('compartment',t))
    saved=pd.read_csv(source(f2/'F2E_overlap_enrichment.csv'))
    first=pd.read_csv(source(f1/'F1C_overlap_enrichment.csv'))
    spatial=pd.read_csv(source(f2/'panelE_overlap/HM_in_loops_fullpeak_combined.csv')).set_index(['QuerySet','TargetSet'])
    rows=[]; integrity=[]; fixed=[]; sp=[]
    for mk in marklist+['DEG','loops']:
        kind='compartment' if mk=='loops' else '2E'
        U=load(kind,mk+('_all' if mk in ('DEG','loops') else '_consensus'))
        for sign in (['up','down','invariant'] if mk=='loops' else ['up','down']):
            name=mk+'_'+sign
            x=load(kind,name)
            labels=hit(U,x)
            matches=bf.overlap(x,U,how='inner',return_index=True)
            unique=matches['index'].nunique()
            inside=within(x,pool)
            print(name,len(x),'hits',unique,'distinct consensus',labels.sum(),'coincident',len(keyset(U)&keyset(x)),'in pooled union',inside.sum())
            integrity.append(dict(query=name,regions=len(x),universe=len(U),exact=len(keyset(U)&keyset(x)),overlap=unique,distinct_parents=sum(labels),pairs=len(matches),in_pool=inside.sum()))
            panels=['2E'] if mk=='loops' else ['1C','2E']
            for panel in panels:
                if panel=='1C':
                    assert keyset(x)==keyset(load('1C',name)) and keyset(U)==keyset(load('1C',mk+('_all' if mk=='DEG' else '_consensus')))
                for t in (states if mk=='loops' else (targets if panel=='2E' else states+tads)):
                    B=load(kind if mk=='loops' else panel,t)
                    D=saved if panel=='2E' else first
                    r=D.loc[D['query'].eq(name)&D.target.eq(t)]
                    if r.empty:continue
                    assert len(r)==1
                    r=r.iloc[0]
                    n=int(hit(x,B).sum())
                    assert n==r.observed and len(x)==r.n_query,(panel,name,t,n,len(x),r.observed,r.n_query)
                    rows.append(dict(panel=panel,query=name,target=t,hits=n,n=len(x),old_log2OR=r.log2OR,old_z=r.z,old_padj=r.padj))
                    if mk!='loops' and len(x)==unique==sum(labels)==len(matches):
                        fixed.append(summary(name,t,'consensus' if mk!='DEG' else 'tested_gene',U,B,labels))
                    if mk=='loops':
                        # Use a single record per unique tested anchor interval and flag each status
                        # independently. An anchor can take part in both a gain and a loss.
                        v=arms.loc[~hit(arms,mask)].copy()
                        v['chosen']=v.direction.eq(name)
                        unit=v.groupby(cols,as_index=False).chosen.max()
                        fixed.append(summary(name,t,'unique_anchor',unit,B,unit.chosen))
                    if mk in marklist and panel=='2E':
                        # Uniform over possible starts, allowing overlapping draws. Exclude queries outside the specified space.
                        q=x.loc[inside].reset_index(drop=True)
                        width=(q.end-q.start).to_numpy()
                        expected=1-placements(bf.subtract(pool,B),width)/placements(pool,width)
                        observed=hit(q,B)
                        tab=interval(q[['chrom']].assign(n=observed.astype(int),expected=expected))
                        low,high=np.quantile(np.log2((boot@tab[:,0])/(boot@tab[:,1])),[.025,.975])
                        h=spatial.loc[(name,t)]
                        sp.append(dict(query=name,target=t,archived_n=len(x),archived_hits=n,archived_mean=h.null_mean,archived_z=h.z,archived_OR=h.log2OR,n=len(q),hits=sum(observed),expected=sum(expected),log2OE=np.log2(sum(observed)/sum(expected)),low=low,high=high))
    for name,data in [('archive',rows),('support',integrity),('fixed',fixed),('spatial',sp)]:
        df=pd.DataFrame(data)
        print(name,len(df))
        df.to_csv(out/(name+'.tsv'),sep='\t',index=False)
    pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'inputs.tsv',sep='\t',index=False)
if __name__=='__main__':
    main(Path(sys.argv[1]))
