# research/reviews/gst/verify.py
"""Second implementation of the pooled EM-seq / GST overlap and chromosome holdout."""
from common import *
import pyBigWig, pysam, re
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import cross_val_predict, PredefinedSplit
from sklearn.metrics import r2_score

HERE=Path(__file__).resolve().parent
PRE=R/'investigations/noncg/results'
HIST=['ac','me3','ub','atac','k4','k36me3','k27me1']

def peak_counts():
    source=M/'peaks/mecp2/MeCP2_annotated.txt'
    d=read(source,usecols=['seqnames','start','end','width','Fold','FDR','Conc_mut','Conc_ctrl']).rename(columns=dict(seqnames='chrom'))
    print(source,hash_file(source))
    assert len(d)==202650 and not d.duplicated(COLUMNS).any()
    d.start-=1
    assert (d.end-d.start==d.width).all()
    d=d[d.chrom.isin(AUTO)]
    d=d.loc[~overlap_mask(d,blacklists()['cre'])].copy()
    assert len(d)==198758
    d['group']=np.where(d.FDR>=.05,'invariant',np.where(d.Fold>0,'up','down'))
    print(pd.crosstab(d.group,np.sign(d.Conc_mut-d.Conc_ctrl)))
    d['artifact']=overlap_mask(d,blacklists()['artifact'])
    e=pd.read_parquet(PRE/'GST401_inputs.parquet').rename(columns=dict(chr='chrom'))
    x=d.merge(e,how='outer',indicator=True,on=COLUMNS,validate='one_to_one',suffixes=['','_prev'])
    assert x._merge.eq("both").all() and x.group.eq(x.group_prev).all() and np.allclose(x.Fold,x.Fold_prev)
    stats=[]
    for key,g in x.groupby("group"):
        for tag,sel in [('all',np.ones(len(g),bool)),('clean',~g.artifact),('noCG',g.nref_200.eq(0)&g.width.eq(401))]:
            good=g.loc[sel].dropna(subset=['CAC_delta'])
            diff=good.CAC_delta
            stats.append(dict(group=key,subset=tag,n=len(g.loc[sel]),observed=len(good),increase=(diff>1e-6).sum(),
                  decrease=(diff< -1e-6).sum(),gain5=(diff>5).sum(),loss5=(diff< -5).sum(),mean_pp=diff.mean(),median_pp=diff.median()))
    t=pd.DataFrame(stats)
    print(t.to_string(index=False))
    write(t,HERE/'counts.tsv')
    # Query every differential window and a fixed sample of below-threshold windows independently.
    # Forward CAC is read at the first C. For a genomic GTG the modified base is at the last G.
    a=pd.concat([x.loc[x.group!='invariant'],x.loc[x.group=='invariant'].sample(1200,random_state=80203)])
    a=a.sort_values(COLUMNS)
    checks=[]
    with (pysam.FastaFile(str(FA)) as db,
          pyBigWig.open(str(P/'new/noncg-combined/nonCG_ctrl.bw')) as ctrl,
          pyBigWig.open(str(P/'new/noncg-combined/nonCG_mut.bw')) as mut):
        for r in a.itertuples():
            seq=db.fetch(r.chrom,r.start-2,r.end+2).upper()
            cg=seq[1:-1].count('CG')
            if r.width==401:assert cg==r.nref_200,(r.chrom,r.start,cg,r.nref_200)
            ids=[m.start()-2 for m in re.finditer('(?=CAC)',seq)]
            ids.extend(m.start() for m in re.finditer('(?=GTG)',seq))
            ids=np.array([i for i in ids if 0<=i<r.width],dtype=int)
            assert len(ids)==r.n_CAC
            # Use full floating point after reading the stored single-precision measurements.
            u,v=[np.array(b.values(r.chrom,r.start,r.end),float)[ids] for b in (ctrl,mut)]
            diff=(v-u)*100
            obs=diff[np.isfinite(diff)]
            assert len(obs)==r.CAC_n
            delta=obs.mean() if len(obs) else np.nan
            assert np.isclose(delta,r.CAC_delta,equal_nan=True,atol=2e-7,rtol=0),(r.chrom,r.start,delta,r.CAC_delta)
            checks.append(dict(chrom=r.chrom,start=r.start,end=r.end,group=r.group,fold=r.Fold,
                      cg_overlap=cg,cac=len(ids),common=len(obs),delta_pp=delta,discrepancy=delta-r.CAC_delta))
    t=pd.DataFrame(checks)
    print("Independent directional and site check",len(t),t.discrepancy.abs().max(),flush=True)
    write(t,HERE/'sites.tsv.gz')
    return x

def prediction(x):
    hist=[f'adult_{mark}_{k}' for mark in HIST for k in ['log','mid']]
    cols=['row','GCpct','nref','signal_ok','cg_coverage',*hist]
    p=W/'retained/noncg/features'
    z=pd.concat([pd.read_parquet(p/(c+'.parquet'),columns=cols,filters=[('feature','=','GST401')]) for c in AUTO])
    x=x.merge(z,on='row',how='left',validate='one_to_one')
    raw=['GCpct','nref','cg_coverage','n_CAC']
    x['cg_coverage']=x.cg_coverage.fillna(0)
    for k in ['adult_mCG_diff','adult_hCG_diff']:
        x.loc[x.nref==0,k]=0
        x[k+'_n']=10*x[k]*x.nref/x.width
        raw.extend([k,k+'_n'])
    x=x.loc[x.signal_ok].dropna(subset=[*hist,*raw,'CAC_delta','CA_delta','CTC_delta','CC_delta','cg_mc_lfc','cg_hmc_lfc'])
    print("Input support",len(x))
    assert len(x)==196641
    scores=[]
    for subset,z in [('clean',x),('below_threshold',x[x.group=='invariant'])]:
        f=PredefinedSplit((z.chrom.str.slice(3).astype(int)-1)%5)
        for name,ext in [('new',[]),('new_CAC',['CAC_delta']),('new_CH',['CA_delta','CAC_delta','CTC_delta','CC_delta'])]:
            pred=cross_val_predict(LinearRegression(),z[raw+hist+ext],z.Fold,cv=f)
            expected=read(PRE/'GST401_sensitivity.tsv').query("outcome=='Fold' and subgroup==@subset and model==@name").iloc[0]
            sc=r2_score(z.Fold,pred)
            assert np.isclose(expected.R2,sc,atol=1e-8,rtol=0)
            scores.append(dict(subset=subset,model=name,n=len(z),R2=sc,previous=expected.R2,error=sc-expected.R2))
    df=pd.DataFrame(scores)
    print(df.to_string(index=False))
    write(df,HERE/'scores.tsv')
if __name__=='__main__':prediction(peak_counts())
