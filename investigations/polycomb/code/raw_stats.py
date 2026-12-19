# investigations/polycomb/code/raw_stats.py
"""Aggregate raw endpoint counts with predefined genomic weights and inspect sensitivity to fragment selection."""
from joint import *
from fragment_quant import inputs as fragment_inputs,DEST,PRIMARY,windows
from scipy.stats import spearmanr
import json

def groups(d):
    sets={}
    def normalize(v):
        a=np.asarray(v,dtype=float)
        assert np.isfinite(a).all() and a.sum()>0
        return a/a.sum()
    for label,file,choose in [
        ('joint','joint_weights_all.tsv.gz',dict(test='combined')),
        ('me3','branch_all_weights.tsv.gz',dict(grouping='me3_d')),
        ('K36','forecast_all_main_weights.tsv.gz',dict(score='k36me2_d')),
        ('K36split','k36_all_weights.tsv.gz',dict(mark='k36me2')),
        ('K36tri','k36_all_weights.tsv.gz',dict(mark='k36me3'))]:
        w=read(TAB/file)
        for name,target in choose.items():w=w[w[name]==target]
        for mode in (['loc','expression','region'] if label in ('K36split','K36tri') else ['raw','loc']):
            v=w[w['mode']==mode].set_index('landmark')
            assert v.index.is_unique and v.index.isin(d.landmark).all()
            full=v.reindex(d.landmark).fillna(0.)
            h=full.w_high.to_numpy();l=full.w_low.to_numpy()
            np.testing.assert_allclose([h.sum(),l.sum()],[1.,1.])
            sets[label+'_'+mode]=(h,l)
    # Test high absolute H3K27me3 responses as a separate, post hoc interpretation.
    selections={'acquired':d.epi_me3_mut,'largest':d.me3_d>=d.me3_d.quantile(.95),
                'refcross':d.cross,'joint_vs_rest':(d.early==3)&(d.k36==1)}
    for k,x in selections.items():
        sets[k]=(normalize(x),normalize(~x))
        if k=='acquired':
            for name in ['simple','expanded']:
                base=['Fold','ub_c','ac_c','ac_d','lnref','lntss','e_me3_c','atac_c']
                if name=='expanded':base+=['pc_c','k36me2_c','k27me1_c','z_c','ring_c','ub_d','gc']
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',PerfectSeparationWarning)
                        a,b,z=weigh(x,d[base])
                except (BalanceFailure,PerfectSeparationWarning) as err:
                    print('unsupported',name,err,flush=True)
                    continue
                sets[k+'_'+name]=(a,b)
    return sets

def matrices(lab,d):
    mf=fragment_inputs(lab)
    mf=mf.sort_values(['condition','rep']).reset_index(drop=True)
    assert (mf.condition=='ctrl').sum()*2==len(mf)
    m=[];index=[]
    for r in mf.itertuples():
        f=DEST/(r.key+'.parquet')
        z=json.loads((DEST/(r.key+'.json')).read_text())
        assert z['source']==r.sha256 and z['sha256']==hash_file(f)
        table=pd.read_parquet(f,use_threads=False).set_index('landmark')
        index.append(z)
        m.append(table.loc[d.landmark].to_numpy(dtype=float))
        if len(m)==1:cols=table.columns.to_list()
        else:assert table.columns.to_list()==cols
    x=np.stack(m,axis=2)
    summary=pd.DataFrame(index)
    assert mf.key.equals(summary.key)
    return mf,summary,{k:x[:,i,:] for i,k in enumerate(cols)}

def ci(values,pair):
    c,m=np.split(values,2)
    if len(c)<2:return dict(estimate=float(m[0]-c[0]),low=np.nan,high=np.nan)
    if pair:
        est=(m-c).mean();se=(m-c).std(ddof=1)/np.sqrt(len(c));df=len(c)-1
    else:
        est=m.mean()-c.mean()
        vc=c.var(ddof=1)/len(c);vm=m.var(ddof=1)/len(m)
        se=np.sqrt(vc+vm)
        df=(vc+vm)**2/(vc**2/(len(c)-1)+vm**2/(len(m)-1))
    b=t.ppf(.975,df)*se
    return dict(estimate=est,low=est-b,high=est+b)

def run(lab):
    a=windows().set_index('landmark')
    d=classify(calibrated(test_frame('all'),'all')[0],'holdout')
    samples,stats,calc=matrices(lab,d)
    subset={'primary':samples.role.eq('primary').to_numpy()}
    if lab=='ring':
        subset['earlier']=~subset['primary']
        subset['all']=np.ones(len(samples),bool)
    if lab=='early':
        subset['batch1']=samples.rep.le(2).to_numpy()
        subset['batch2']=samples.rep.ge(3).to_numpy()
    vars=groups(d)
    rows=[];libs=[];trace=[]
    for method in PRIMARY:
        depth=stats[method].to_numpy()
        for region in ['local','flank','core','near','body']:
            if region=='flank':
                if method=='overlap':continue
                raw=calc[method+'_wide']-calc[method+'_local']
            else:raw=calc[method+'_'+region]
            mask=a.loc[d.landmark,'wide_clean'].to_numpy() if region=='flank' else np.ones(len(d),bool)
            assert raw.min()>=0 and depth.min()>0
            value=raw/depth[None,:]*1e6
            if method in ('map30','unique') and region=='local':
                for j,s in samples.iterrows():
                    trace.append(pd.DataFrame(dict(landmark=d.landmark,mode=method,key=s.key,raw=raw[:,j].astype(int),CPM=value[:,j])))
            for target,(wh,wl) in vars.items():
                h=wh*mask;l=wl*mask
                h/=h.sum();l/=l.sum()
                high=h@value;low=l@value
                if min(high.min(),low.min())<=0:
                    raise ValueError((lab,method,region,target,'no usable signal'))
                contrast=np.log2(high/low)
                for j,s in samples.iterrows():
                    libs.append(dict(group=target,mode=method,region=region,key=s.key,condition=s.condition,rep=s.rep,role=s.role,
                             high_cpm=high[j],low_cpm=low[j],logratio=contrast[j]))
                for sub,select in subset.items():
                    p=samples[select]
                    n=sum(select)//2
                    assert p.condition.tolist()==['ctrl']*n+['mut']*n
                    assert p.rep.tolist()[:n]==p.rep.tolist()[n:]
                    v=contrast[select];hi=high[select];lo=low[select]
                    point=ci(v,pair=True);free=ci(v,pair=False)
                    rows.append(dict(group=target,mode=method,region=region,cohort=sub,n=n,
                            ess_high=1/(h@h),ess_low=1/(l@l),n_high=int((h>0).sum()),n_low=int((l>0).sum()),
                            **point,welch_low=free['low'],welch_high=free['high'],
                            min_pair=np.min(v[n:]-v[:n]),max_pair=np.max(v[n:]-v[:n]),
                            all_cross_min=np.min(v[n:])-np.max(v[:n]),all_cross_max=np.max(v[n:])-np.min(v[:n]),
                            high_change=np.log2(hi[n:]).mean()-np.log2(hi[:n]).mean(),
                            low_change=np.log2(lo[n:]).mean()-np.log2(lo[:n]).mean()))
    m=pd.DataFrame(rows);v=pd.DataFrame(libs)
    assert not m.duplicated(['group','mode','region','cohort']).any()
    write(m,TAB/f'fragment_effects_{lab}.tsv.gz')
    write(v,TAB/f'fragment_readouts_{lab}.tsv.gz')
    write(pd.concat(trace,ignore_index=True),TAB/f'fragment_sites_{lab}.tsv.gz')
    key=m[(m['mode']=='map30')&(m.region=='local')]
    print(key[['group','cohort','n','ess_high','ess_low','estimate','low','high','high_change','low_change']].round(3).to_string(index=False))
    if lab=='early':test_early(d,samples,stats,calc)
def test_early(d,samples,metadata,calc):
    rows=[]
    for mode in PRIMARY:
        raw=calc[mode+'_local']
        cpm=raw/metadata[mode].to_numpy()[None,:]*1e6
        assert raw.shape==(len(d),8)
        for definition,vals in [('CPM',np.log2(cpm+.25)),('rank',st.rankdata(raw,axis=0)/len(d))]:
            for scope,ids in [('all',[0,1,2,3]),('batch1',[0,1]),('batch2',[2,3])]:
                v=vals[:,[j+4 for j in ids]].mean(axis=1)-vals[:,ids].mean(axis=1)
                h=v>np.quantile(v[~d.held],2/3)
                joint=h&(d.k36==1)
                for lab,k in [('all',np.ones(len(d),bool)),('holdout',d.held)]:
                    hi=joint&k;lo=~joint&k
                    rows.append(dict(mode=mode,definition=definition,scope=scope,pop=lab,
                       rho=st.spearmanr(v[k],d.e_me3_d[k]).statistic,adult_rho=st.spearmanr(v[k],d.me3_d[k]).statistic,
                       n_high=int(hi.sum()),n_other=int(lo.sum()),acquired_high=int(d.relative_new[hi].sum()),
                       acquired_other=int(d.relative_new[lo].sum()),q10_high=int(d.cross[hi].sum()),q10_other=int(d.cross[lo].sum()),
                       level_difference=d.me3_d[hi].mean()-d.me3_d[lo].mean()))
    write(pd.DataFrame(rows),TAB/'early_fragment_check.tsv')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('label',choices=['adult','early','ring','me1','ac','ub','k4'])
    run(ap.parse_args().label)
