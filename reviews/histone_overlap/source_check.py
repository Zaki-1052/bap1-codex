# reviews/histone_overlap/source_check.py
"""Trace matched overlap runs without assuming that either is the final manuscript panel."""
from pathlib import Path
from functools import lru_cache
import os,sys,hashlib,shutil,itertools
import numpy as np
import pandas as pd
import bioframe as bf

LAB=Path(os.environ.get('LAB_RS','/data2/rs_256'))
DIR=LAB/'workdir'
OVER=DIR/'overlap'
RUN=OVER/'runs'
AGE=RUN/'261023_H2Aub_fullpeak_rerun'
HM=RUN/'261101_HM_crosswise'
REPOS=Path(os.environ['REPOS'])
ROOT=Path(__file__).resolve().parent
AUTO=[f'chr{i}' for i in range(1,20)]
POS=['chrom','start','end']
files={}
def source(p):
    if p not in files:
        with p.open('rb') as stream:sha=hashlib.file_digest(stream,'sha256').hexdigest()
        files[p]=(p.stat().st_size,p.stat().st_mtime_ns,sha)
    return p
def manifest(name):
    pd.DataFrame([[k,*v] for k,v in files.items()],columns=['path','bytes','mtime_ns','sha256']).to_csv(name,index=False,sep='\t')

def intervals(path):
    v=pd.read_table(source(path),header=None,names=POS,usecols=[0,1,2])
    v=v.loc[v.chrom.isin(AUTO)].reset_index(drop=True)
    assert v.end.gt(v.start).all() and v.start.ge(0).all()
    return v
def counts(a,b):
    n=np.zeros(len(a),dtype=int)
    for c,i in a.groupby('chrom').indices.items():
        t=b.loc[b.chrom.eq(c)]
        n[i]=np.searchsorted(np.sort(t.start),a.end.to_numpy()[i])-np.searchsorted(np.sort(t.end),a.start.to_numpy()[i],side='right')
    return n
def union(x):
    return bf.merge(x[POS],min_dist=0)[POS]
mask=intervals(DIR/'Func_annotation_v2/mm10_permutation_mask.bed')
def clean(x):
    return x[counts(x,mask)==0].reset_index(drop=True)
def keys(x):
    return set(x[POS].itertuples(index=False,name=None))
def covered_bp(a,b):
    t=bf.overlap(a[POS],b[POS],how='inner',return_overlap=True)
    return (t.overlap_end-t.overlap_start).sum()

def empirical_mean(universe,b,w,once):
    # The actual installed sampler ignores interval starts. A footprint ending at E is treated as [0,E).
    # With all endpoints greater than the largest width, every prefix admits E-w+1 possible starts.
    # Rounded uniform outer endpoints have negligible half-unit differences.
    assert min(b.start.min(),universe.end.min())>max(w)
    legal=universe.end.sum()-len(universe)*(w-1)
    # A target [s,t) is hit from [s-w+1,t). For each chromosome and query width,
    # count legal starts through the last prefix that intersects this interval.
    total=np.zeros_like(w,dtype=np.int64)
    for c,q in universe.groupby('chrom'):
        E=np.sort(q.end.to_numpy())
        t=b[b.chrom.eq(c)].sort_values('start')
        S=t.start.to_numpy(); T=t.end.to_numpy()
        # Prefix endpoint totals above a threshold.
        tail=np.r_[E[::-1].cumsum()[::-1],0]
        def pos(v):
            i=np.searchsorted(E,v)
            return tail[i]-(len(E)-i)*v
        # Number of (prefix, target) pairs admitting a one-base placement inside the target.
        base=(pos(S)-pos(T)).sum()
        # Increasing width adds min(w-1, E-t) opportunities whenever E>t.
        available=len(E)-np.searchsorted(E,T,side='right')
        lo=len(E)-available
        hi=np.searchsorted(E,T+w.max())
        k=np.maximum(0,hi-lo)
        if k.sum():
            endpoints=np.arange(k.sum())+np.repeat(lo-(k.cumsum()-k),k)
            gap=E[endpoints]-np.repeat(T,k)
            assert gap.min()>0
            hist=np.bincount(gap,minlength=w.max())
            gain=available.sum()-hist.cumsum()
            extra=np.r_[0,gain.cumsum()][w-1]
        else:extra=(w-1)*available.sum()
        total+=base+extra
        if once:
            # Expanded targets can overlap. For disjoint targets ordered along a chromosome
            # subtract each extra count by intersecting its valid-start range with the previous one.
            # Simpler: compute the exact miss count from complete and partial intertarget gaps.
            assert np.all(S[1:]>=T[:-1])
            lengths=np.r_[S-np.r_[0,T[:-1]],np.maximum(0,E-np.r_[0,T][np.searchsorted(S,E,side='right')])]
            multiplicity=np.r_[len(E)-np.searchsorted(E,S),np.ones_like(E)]
            order=np.argsort(lengths); lengths=lengths[order]; reps=multiplicity[order]
            i=np.searchsorted(lengths,w)
            misses=np.r_[(reps*lengths)[::-1].cumsum()[::-1],0][i]-(w-1)*np.r_[reps[::-1].cumsum()[::-1],0][i]
            total+=E.sum()-len(E)*(w-1)-misses-(base+extra)
    return total/legal

def test_sampler():
    # Independent integer enumeration with adjacent targets, partially overlapping prefixes and distinct chromosomes.
    s=pd.DataFrame([['chr1',7,14],['chr1',17,28],['chr1',31,39],['chr2',22,37]],columns=POS)
    b=pd.DataFrame([['chr1',12,13],['chr1',14,19],['chr1',22,27],['chr1',27,29],['chr2',18,26]],columns=POS)
    for once in [False,True]:
        ys=[]
        for width in range(1,10):
            trials=pd.DataFrame([(c,a,a+width) for c,_,e in s.itertuples(index=False,name=None) for a in range(e-width+1)],columns=POS)
            v=counts(trials,b)
            ys.append((v>0).mean() if once else v.mean())
        np.testing.assert_allclose(empirical_mean(s,b,np.arange(1,10),once),ys)

def reproduce(out):
    print(sys.version,np.__version__,pd.__version__,bf.__version__)
    test_sampler()
    print('Small exhaustive tests passed')
    out.mkdir(exist_ok=False)
    for path in [AGE/'run_h2aub_spatial.R',AGE/'build_beds.sh',AGE/'run.log',AGE/'run.sh',HM/'run_261101_HM_crosswise.R',
                 RUN/'261101_inputs_capped/prep_capped_inputs.py',OVER/'regioneReloaded.R',
                 REPOS/'astra-sources/research/bap1-paper.md',REPOS/'lab_notes/bap1-paper.md']:
        source(path)
    assert files[REPOS/'lab_notes/bap1-paper.md'][-1]==files[REPOS/'astra-sources/research/bap1-paper.md'][-1]
    rows=[]
    for directory,tag,once in [(HM,'adult',True),(AGE,'development',False)]:
        folder=directory/('spatial_fullpeak' if once else 'spatial')
        csv,=[*folder.glob('*_combined.csv')]
        pdf,=[*folder.glob('*_log2OR_heatmap.pdf')]
        shutil.copyfile(source(pdf),out/(tag+'_candidate.pdf'))
        shutil.copyfile(source(csv),out/(tag+'_candidate.csv'))
        d=pd.read_csv(csv)
        beds={q:clean(intervals(directory/'beds'/(q+'.bed'))) for q in d.QuerySet.unique()}
        for query,a in beds.items():
            key=query.split('_')[0]
            candidate=directory/'beds'/(key+'_consensus.bed') if once else directory/'universes'/('U_'+key+'.bed')
            u=union(clean(intervals(candidate)))
            ww=(a.end-a.start).to_numpy()
            matched=counts(a,u)>0
            for target,b in beds.items():
                check=d[(d.QuerySet==query)&(d.TargetSet==target)].iloc[0]
                v=counts(a,b)
                hit=(v>0).sum() if once else v.sum()
                assert len(a)==check.n_query and hit==check.observed,(query,target,hit,check.observed)
                p=empirical_mean(u,union(b) if once else b,ww,once)
                expected=p.sum()
                rows.append(dict(run=tag,query=query,target=target,n_query=len(a),query_hits_own_space=matched.sum(),
                                 any_hit=sum(v>0),pair_hits=sum(v),archive_hits=hit,
                                 archive_mean=check.null_mean,archive_sd=check.null_sd,archive_z=check.z,
                                 prefix_mean=expected,delta_in_MC_SE=(expected-check.null_mean)/(check.null_sd/100),
                                 archive_log2OR=check.log2OR,archive_padj=check.padj))
            print(tag,query,len(a),'outside any own background peak',sum(~matched))
    summary=pd.DataFrame(rows)
    print(summary.groupby('run').delta_in_MC_SE.agg(['mean','std','min','max','size']))
    summary.to_csv(out/'sampler.tsv',sep='\t',index=False)
    manifest(out/'archive_sources.tsv')

if __name__=='__main__':reproduce(Path(sys.argv[1]))
