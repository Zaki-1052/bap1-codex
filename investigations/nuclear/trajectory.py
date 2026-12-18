# investigations/nuclear/trajectory.py
"""Test independent granule-cell timing and the specificity of Etv1/Brd4 responses."""
from phenotypes import *
from itertools import combinations
sys.path.insert(0,str(R/'investigations/specificity'))
from split import multiple_regions
from scipy.stats import t as student
from functools import lru_cache
import json
CT=['core_mc','core_hmc','core_sum','flank_mc','flank_hmc','flank_sum','focal_mc','focal_hmc','focal_sum']
ORDER=batches(MARKS).reset_index(drop=True)
HIST=ORDER.track.to_list()
DATASETS=dict(lineage=W/'retained/lineage/loci',frank=W/'retained/development/frank')
@lru_cache(maxsize=1)
def load(panel):
    path=DATASETS[panel]
    x=pd.read_parquet(path/'anchors.parquet',use_threads=False)
    d=pd.read_parquet(LAYER/'combined.parquet',filters=[('panel','=',panel)],use_threads=False)
    assert np.array_equal(x.index,d.source_index) and np.array_equal(x.center,d.center)
    assert np.array_equal(d.start,d.center-500) and np.array_equal(d.end,d.center+501)
    if panel=='lineage':
        idx=read(R/'investigations/lineage/results/distance_check.tsv.gz')
        assert x.chrom.equals(idx.chrom) and np.array_equal(x.center,idx.center)
        mask=idx.strict.to_numpy()
        d['ref_type']=x.ref_type.values
        d['frank_free']=x.separate_frank.to_numpy()
    else:
        mask=(x.clean&x.distal).to_numpy()
        d['ac_frank']=x.ac_class.values
    valid,dna=multiple_regions(path)
    keep=mask&valid
    q=pd.read_parquet(path/'near.parquet',columns=['index_anchor','ncg','nref',*HIST],use_threads=False)
    assert np.array_equal(q.index_anchor,x.index)
    d['ncg']=q.ncg.to_numpy()
    d['nref']=q.nref.to_numpy()
    d['external_id']=panel
    e=read(TAB/'etv_ac_loci.tsv.gz')
    d['etv_bound']=overlap_mask(d,e)
    d['inside_enh']=overlap_mask(d,read(TAB/'enh_loci.tsv.gz'))
    d=d.loc[keep].reset_index(drop=True)
    q=q.loc[keep].reset_index(drop=True)
    sig=q[HIST].to_numpy(float)
    assert np.isfinite(sig).all() and sig.min()>=-1.e-5
    y=dna[keep]
    assert np.isfinite(y).all() and y.shape==(len(d),16,9)
    return d,np.maximum(sig,0),y

def public_scores(d,pseudocount):
    k=d[['d4','d8','d14','etv','brd','wt_brd']].copy()
    k.columns=['ctrl4','ctrl8','ctrl14','KD_Etv1','KD_Brd4','P22_Brd4']
    z=np.log2(k+pseudocount)
    z['timing']=z.ctrl14-z.ctrl4
    z['time1']=z.ctrl8-z.ctrl4
    z['time2']=z.ctrl14-z.ctrl8
    z['Etv1']=z.ctrl8-z.KD_Etv1
    z['Brd4']=z.ctrl8-z.KD_Brd4
    z['strength']=(z.ctrl14+z.ctrl4)/2
    return z

def regime(d,panel):
    for cutoff in [.07,.15,.30]:
        yield f'ctrl8_{cutoff:g}',.05,d.d8.ge(cutoff)
    yield 'mean4_14',.05,((d.d4+d.d14)/2).ge(.15)
    yield 'outside_ED9c',.05,d.d8.ge(.15)&~d.etv_bound
    yield 'outside_enh',.05,d.d8.ge(.15)&~d.inside_enh
    yield 'pc01',.01,d.d8.ge(.15)
    yield 'pc1',.1,d.d8.ge(.15)
    if panel=='lineage':
        yield 'separate_Frank',.05,d.d8.ge(.15)&d.frank_free
        yield 'GC_markers',.05,d.d8.ge(.15)&d.ref_type.str.startswith('GC_',na=False)
        yield 'P14_mature',.05,d.d8.ge(.15)&d.ref_type.eq('GC_mature_P14')
        yield 'P63_mature',.05,d.d8.ge(.15)&d.ref_type.eq('GC_mature_P63')
    else:
        yield 'Frank_both',.05,d.d8.ge(.15)&d.ac_frank.eq('Both')

def make_groups(z,score,columns):
    # Hold middle-stage signal and optional age/perturbation scores close. Define both tails
    # within the same stratum, without seeing either lab genotype's molecular measurements.
    g=np.zeros(len(z),dtype=int)
    for key in columns:
        tmp=pd.DataFrame(dict(group=g,level=z[key]))
        width=10 if len(columns)==1 else 5
        sub=tmp.groupby('group')['level'].transform(lambda s:pd.qcut(s,width,labels=False,duplicates='drop'))
        assert sub.notna().all()
        g=g*width+sub.to_numpy(int)
    f=pd.DataFrame(dict(group=g,feature=z[score]))
    portion=f.groupby('group')['feature'].rank(pct=True,method='average')
    lo=portion<=.20
    hi=portion>.80
    assert not (lo&hi).any()
    return g,np.where(lo,-1,np.where(hi,1,0))

TESTS=[('timing',['ctrl8']),('timing',['ctrl8','strength']),('Etv1',['ctrl8']),('Etv1',['ctrl8','timing']),
       ('Brd4',['ctrl8']),('Brd4',['ctrl8','timing']),('timing',['ctrl8','Etv1']),('timing',['ctrl8','Brd4']),
       ('Etv1',['ctrl8','Brd4']),('time1',['ctrl8','ctrl14']),('time2',['ctrl8','ctrl4'])]

def genotype_means(signal,y,u,v,info):
    # Each sample contributes a single aggregate for each group of positions.
    # Store both aggregate and mean-log contrasts to expose low-coverage sensitivity.
    a,b=signal[u].mean(0),signal[v].mean(0)
    assert np.all(a>0)&np.all(b>0)
    stat=[('ratio',np.log2(a/b)),('average_log',np.log2(signal[u]+.25).mean(0)-np.log2(signal[v]+.25).mean(0))]
    rows=[];libs=[]
    for key,z in stat:
        for name,age,f in assays(z,ORDER):rows.append(dict(**info,method=key,mark=name,stage=age,**f))
        if info['regime']=='ctrl8_0.15':
            libs.append(ORDER[['mark','track','stage','condition','batch']].assign(**info,method=key,contrast=z,avg_high=a,avg_low=b))
    p,q=y[u].mean(0),y[v].mean(0)
    for j,name in enumerate(CT):
        values=p[:,j]-q[:,j]
        for age,f in dna_effect(values):
            extra={}
            if age=='adult':
                contrast=values[12:]-values[8:12]
                extra=dict(B1=contrast[::2].mean(),B2=contrast[1::2].mean())
            rows.append(dict(**info,method='mean',mark=name,stage=age,**f,**extra))
        if info['regime']=='ctrl8_0.15':
            libs.append(META[['sample_id','stage','condition','batch']].rename(columns={'sample_id':'track'}).assign(
              **info,method='mean',mark=name,contrast=values,avg_high=p[:,j],avg_low=q[:,j]))
    return rows,libs

def summary(panel):
    d,protein,dna=load(panel)
    tags=[];results=[];library=[];assign=[]
    for key,pc,mask in regime(d,panel):
        eligible=np.flatnonzero(mask.to_numpy())
        print(panel,key,'eligible',len(eligible),flush=True)
        if len(eligible)<250:continue
        sub=d.loc[eligible].reset_index(drop=True)
        z=public_scores(sub,pc)
        for score,cofactors in TESTS:
            g,group=make_groups(z,score,cofactors)
            a=group==1;b=group==-1
            u=eligible[a];v=eligible[b]
            if min(len(u),len(v))<35:raise ValueError((key,score,len(u),len(v)))
            info=dict(panel=panel,regime=key,score=score,stratified_by='_'.join(cofactors),
                      n=len(group),n_high=len(u),n_low=len(v),pseudocount=pc)
            if key=='ctrl8_0.15':
                assign.append(sub[['chrom','center','source_index']].assign(panel=panel,score=score,
                             stratified_by='_'.join(cofactors),stratum=g,group=group))
            for cov in z:
                diff=z[cov][a].mean()-z[cov][b].mean()
                tags.append(dict(**info,measurement=cov,avg_high=z[cov][a].mean(),avg_low=z[cov][b].mean(),
                           diff=diff,sd=z[cov].std(),rho=spearmanr(z[score],z[cov]).statistic))
            obs,libs=genotype_means(protein,dna,u,v,info)
            library.extend(libs);results.extend(obs)
    selected=pd.DataFrame(results)
    write(selected,TAB/f'{panel}_timing.tsv.gz')
    write(pd.DataFrame(tags),TAB/f'{panel}_timing_balance.tsv.gz')
    write(pd.concat(library,ignore_index=True),TAB/f'{panel}_timing_libraries.tsv.gz')
    u=pd.concat(assign,ignore_index=True)
    u.to_parquet(TAB/f'{panel}_timing_groups.parquet',compression='zstd',index=False)
    main=selected.query("regime=='ctrl8_0.15' and method!='average_log' and mark in ('ac','atac','ub','focal_hmc','core_sum') and stage in ('P12','adult')")
    print(main.pivot(index=['score','stratified_by','n_high','n_low'],columns=['mark','stage'],values='delta').round(3).to_string(),flush=True)

if __name__=='__main__':
    for panel in DATASETS:summary(panel)

