# investigations/polycomb/code/me1_forecast.py
"""Does preexisting or responsive H3K27me1 distinguish subsequent or coincident H3K27me3?

Use the 4,752 prespecified H2AK119ub gain summits. Rank by a disjoint subset
of H3K27me1 and ask if the ranking recurs in the unused measurement. H3K27me3
is an outcome in different library sets. Separating the two measurement ages
does not establish the order of molecular events in individual cells.
"""
from age_interaction import estimate as compare_ages
from age_scores import *
from side_evidence import chromosome_draws,population_contrast
from me1_sides import raw_centers
from coding_counts import roster
import argparse

MATCHES=['raw','local','initial','joint','adult_A','adult_B']
METHODS=['map30','unique']
def load_panel():
    x=classify(calibrated(test_frame('all'),'all')[0],'holdout').reset_index(drop=True)
    assert len(x)==4752
    k=assay_panels(x)
    for label,v in k.items():
        x[label+'_ctrl']=v[:,0].mean(axis=1)
        x[label+'_change']=(v[:,1]-v[:,0]).mean(axis=1)
    a=rnamatrix(x)
    x['initial_rna']=a[:,0,[0,1,3]].mean(axis=1)
    x['held_rna']=(a[:,1,[2,4,5,6]]-a[:,0,[2,4,5,6]]).mean(axis=1)
    return x

def signals(d,label,mode):
    s=roster(label)
    z,dep=raw_centers(d,s,mode)
    assert z.min()>=0 and dep.min()>0
    rate=z*1e6/dep[None,:]
    return s,z,rate

def panels(d,mode):
    profiles={};name={}
    for k in ['early','adult']:
        s,n,y=signals(d,k,mode)
        assert s.condition.to_list()==['ctrl']*4+['mut']*4
        assert s.rep.to_list()==[1,2,3,4]*2
        profiles[k]=y
        name[k]=s
    return profiles,name

def values(v,label):
    z=np.log2(.25+v).reshape(len(v),2,-1)
    if label=='normal':assert z.shape[2]==2
    else:assert label=='me1' and z.shape[2]==4
    splits=[[0],[1]] if label=='normal' else [[0,1],[2,3]]
    for i,ix in enumerate(splits):
        q=z[:,:,ix].mean(axis=2)
        r=z[:,:,splits[1-i]].mean(axis=2)
        features={'P12':(q[:,0],r[:,0]),'P94':(q[:,1],r[:,1]),'P94_minus_P12':(q[:,1]-q[:,0],r[:,1]-r[:,0])} if label=='normal' else {
                        'ctrl':(q[:,0],r[:,0]),'delta':(q[:,1]-q[:,0],r[:,1]-r[:,0]),'mut':(q[:,1],r[:,1])}
        for name,(a,b) in features.items():
            yield i,name,a,b

def design(d,method):
    if method=='raw':return pd.DataFrame(index=d.index)
    v=design_forecast(d,'loc','k27me1_c')
    if method=='local':return v
    for k in ['initial_rna','k36me2_ctrl','k36me3_ctrl','pc_c','z_c','e_ub_c','e_ac_c','f_ac_c','f_ub_c']:
        v[k]=d[k]
        if k in ['initial_rna','k36me2_ctrl','k36me3_ctrl','pc_c']:v[k+'_sq']=d[k]**2
    if method=='initial':return v
    for k in ['k36me2_change','e_me3_d','e_ac_d','e_ub_d']:
        v[k]=d[k];v[k+'_sq']=d[k]**2
    if method in ['adult_A','adult_B']:
        v['adult_ctrl']=d[method]
        v['adult_ctrl_sq']=d[method]**2
    return v

def balance(d,assign,check,method):
    cut=np.quantile(assign,[.25,.75])
    if cut[1]<=cut[0]:raise BalanceFailure('overlapping assignment thresholds')
    high=assign>=cut[1];low=assign<=cut[0]
    use=high|low
    selected=d[use].reset_index(drop=True)
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        h,l,bal=weigh(high[use],design(selected,method))
    weights=np.zeros((len(d),2));weights[use]=np.column_stack([h,l])
    j=weights[:,0]-weights[:,1]
    info=dict(cut_low=cut[0],cut_high=cut[1],n_upper=high.sum(),n_lower=low.sum(),ess_upper=1/(h@h),ess_lower=1/(l@l),
              smd=bal.weighted_smd.abs().max() if len(bal) else 0.,chosen=j@assign,validation=j@check,
              held_RNA=j@d.held_rna,early_K27=j@d.e_me3_d,adult_K27=j@d.me3_d,
              K36_change=j@d.k36me2_change,ac_change=j@d.ac_d,ub_change=j@d.ub_d,
              natural_nupper=(check[high]>np.median(check)).sum(),natural_nlower=(check[low]<=np.median(check)).sum())
    return weights,info,high,low

def evaluate(d,source,meta,method,w):
    h,l=w.T
    fn=chromosome_draws(d.chrom.to_numpy())
    rows=[];libs=[]
    for statistic in ['ratio','meanlog']:
        values=[];boots=[]
        for stage in ['early','adult']:
            y=source[stage]
            ix=np.arange(8)
            if stage=='adult':
                if method=='adult_A':ix=np.array([2,3,6,7])
                if method=='adult_B':ix=np.array([0,1,4,5])
            v,q=population_contrast(y[:,ix],h,l,fn,statistic=statistic,pseudo=.25)
            assert np.isfinite(q).all()
            a=h@y;b=l@y
            for idx,k in enumerate(ix):
                libs.append(dict(statistic=statistic,stage=stage,key=meta[stage].key.iloc[k],
                            group=meta[stage].condition.iloc[k],age=meta[stage].age.iloc[k],rep=meta[stage].rep.iloc[k],
                            upper=a[k],lower=b[k],contrast=v[idx]))
            values.append(v)
            n=len(v)//2
            boots.append(q[:,n:].mean(axis=1)-q[:,:n].mean(axis=1))
        a=compare_ages(values)
        for lab,v in zip(['early','adult','interaction'],[boots[0],boots[1],boots[1]-boots[0]]):
            a[lab+'_chr_low'],a[lab+'_chr_high']=np.quantile(v,[.025,.975])
        a['RNA_held']=(h-l)@d.held_rna
        a['K36_change']=(h-l)@d.k36me2_change
        a['H3K27ac']=(h-l)@d.ac_d
        a['H2Aub']=(h-l)@d.ub_d
        a['weighted_new_upper']=h@d.relative_new
        a['weighted_new_lower']=l@d.relative_new
        rows.append(dict(statistic=statistic,**a))
    return rows,libs

def qc(d,s,n,y,mode,label):
    rho=st.spearmanr(np.log2(.25+y),axis=0).statistic
    assert np.isfinite(rho).all()
    out=[]
    for i,r in s.iterrows():
        high=r.condition in ['mut','P94']
        ref=d.k27me1_m if high and label!='normal' else d.k27me1_c
        out.append(dict(mode=mode,key=r.key,label=r.label,group=r.condition,rep=r.rep,age=r.age,
             mean_pairs=n[:,i].mean(),median_pairs=np.median(n[:,i]),zero=(n[:,i]==0).sum(),
             rho_to_bap_proxy=st.spearmanr(n[:,i],ref).statistic,**{k:v for k,v in zip(s.key,rho[i])}))
    return out

def analyze(label):
    d=load_panel()
    summary=[];detail=[];failed=[];libraries=[];events=[];sweights=[];correlations=[];quality=[]
    for mode in METHODS:
        s,n,y=signals(d,label,mode)
        quality+=qc(d,s,n,y,mode,label)
        signals_out,name=panels(d,mode)
        d['adult_A']=np.log2(.25+signals_out['adult'][:,:2]).mean(axis=1)
        d['adult_B']=np.log2(.25+signals_out['adult'][:,2:4]).mean(axis=1)
        scores={}
        for split,tag,assigned,check in values(y,label):
            correlations.append(dict(source=label,mode=mode,split=split,score=tag,rho=st.spearmanr(assigned,check).statistic,
                early=st.spearmanr(assigned,d.e_me3_d).statistic,adult=st.spearmanr(assigned,d.me3_d).statistic,
                K36=st.spearmanr(assigned,d.k36me2_change).statistic,RNA=st.spearmanr(assigned,d.held_rna).statistic))
            for scheme in MATCHES if mode=='map30' else ['local','joint']:
                common=dict(source=label,mode=mode,split=split,score=tag,match=scheme)
                try:audit=balance(d,assigned,check,scheme)
                except (BalanceFailure,PerfectSeparationWarning) as exc:
                    failed.append(dict(**common,error=str(exc)))
                    continue
                w,info,high,low=audit
                detail.append(dict(**common,**info))
                scores.setdefault((tag,scheme),[]).append(w)
                if scheme=='raw':
                    retained=high|low
                    for event in ('relative_new','cross','positive_both','GT1'):
                        z=compare(d[retained],high[retained],d.loc[retained,event],event,'extreme_only')
                        if min(z['events_case'],z['events_other'])==0:z['rr_lo']=z['rr_hi']=np.nan
                        events.append({**common,**z})
        for (tag,scheme),split_weights in scores.items():
            if len(split_weights)!=2:
                print('not aggregated',label,mode,tag,scheme,'supported',len(split_weights),flush=True)
                continue
            w=np.mean(split_weights,axis=0)
            np.testing.assert_allclose(w.sum(axis=0),[1.,1.])
            rows,lib=evaluate(d,signals_out,name,scheme,w)
            key=dict(source=label,mode=mode,score=tag,match=scheme)
            summary.extend([{**key,**r} for r in rows])
            libraries.extend([{**key,**r} for r in lib])
            sweights.append(pd.DataFrame(dict(landmark=d.landmark,high=w[:,0],low=w[:,1])).assign(**key))
        print(mode,len(summary),'estimates',len(failed),'unsupported',flush=True)
    out=pd.DataFrame(summary)
    for kind,records in [('effects',out),('splits',pd.DataFrame(detail)),('events',pd.DataFrame(events)),
          ('quality',pd.DataFrame(quality)),('agreement',pd.DataFrame(correlations)),
          ('failures',pd.DataFrame(failed,columns=['source','mode','split','score','match','error']))]:
        write(records,TAB/f'me1_{label}_{kind}.tsv')
    write(pd.DataFrame(libraries),TAB/f'me1_{label}_libs.tsv.gz')
    write(pd.concat(sweights,ignore_index=True),TAB/f'me1_{label}_weights.tsv.gz')
    print(pd.DataFrame(correlations).round(3).to_string(index=False))
    print(out[out['mode'].eq('map30')&out.statistic.eq('ratio')][['score','match','early','adult','adult_low','adult_high',
               'adult_chr_low','adult_chr_high','interaction','K36_change','RNA_held']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=['me1','normal'])
    analyze(p.parse_args().label)
