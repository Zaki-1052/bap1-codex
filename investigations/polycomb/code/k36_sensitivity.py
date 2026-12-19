# investigations/polycomb/code/k36_sensitivity.py
"""Assess how much of the K36me3 ranking is stable to a hypothesized H3K27me3-like component.

The estimated component is not calibrated off-target capture. It uses only an independent
set of mostly silent intervals as a biological and technical sensitivity scale.
"""
from k36split import *
from specificity import group_sites,values
from specificity_panel import FOLDER

MARKS_TO_PROBE=['k36me3','k36me2']
def arr(q,mark):
    return np.stack([values(q,mark,gt) for gt in ('ctrl','mut')],axis=1)
def delta(z):
    return (z[:,1]-z[:,0]).mean(axis=1)
def alphas(m,signal,h36,h27,marker,code):
    quiet=m.quiet.to_numpy()
    # Assign regions using the public P21 IP, avoiding all lab H3K27me3 in this step.
    left,right=np.quantile(signal[quiet],[.10,.90])
    h=quiet&(signal>right)
    l=quiet&(signal<left)
    assert min(h.sum(),l.sum())>=140
    # Sample-specific K36 immunoreactivity scaled to the corresponding genotype's K27 signal.
    high,low=h36[h].mean(axis=0),h36[l].mean(axis=0)
    kh,kl=h27[h].mean(axis=0),h27[l].mean(axis=0)
    assert np.all(kh>kl)
    diff=(high-low)/(kh-kl)[:,None]
    maxmix=high/kh[:,None]
    rows=[]
    for i,gt in enumerate(['ctrl','mut']):
        for j,name in enumerate(tracknames(marker,gt)):
            rows.append([marker,code,name,gt,h.sum(),l.sum(),kh[i],kl[i],high[i,j],low[i,j],diff[i,j],maxmix[i,j]])
    return diff,maxmix,rows

def projected(d,x,z,cases,marker,method,code):
    ans=[]
    for group,mask in cases.items():
        y=x[mask].mean(axis=0)
        b=z[mask].mean(axis=0)
        real=y[1]-y[0]
        pred=b[1]-b[0]
        rem=real-pred
        ans.append([marker,code,method,group,int(mask.sum()),y[0].mean(),y[1].mean(),real.mean(),pred.mean(),rem.mean(),rem.min(),rem.max()])
    return ans

def weighscore(d,x,y,held,ac,rna,marker,spec,code):
    # Exposure: rank measured changes or a signed residual. Only the disjoint K27 tracks are outcomes.
    score=delta(x)
    z=np.quantile(score,[.25,.75])
    keep=(score<=z[0])|(score>=z[1])
    q=d[keep].reset_index(drop=True)
    target=score[keep]>=z[1]
    cov=design_forecast(q,'loc',marker+'_d')
    w,l,bal=weigh(target,cov)
    readout=np.log2(np.tensordot(w,y[keep],axes=1)/np.tensordot(l,y[keep],axes=1))
    contact=readout[1]-readout[0]
    e=(w-l)@rna[keep]
    high,low=score[keep][target],score[keep][~target]
    return dict(mark=marker,mode=spec,half=code,n=len(d),high_n=len(high),low_n=len(low),high_ess=1/(w@w),low_ess=1/(l@l),
          max_smd=bal.weighted_smd.abs().max(),held_27=contact.mean(),min_27=contact.min(),max_27=contact.max(),
          held_27_log1p=(w-l)@held[keep],held_rna=e.mean(),min_rna=e.min(),max_rna=e.max(),
          change_score=(w-l)@score[keep],raw_k36=(w-l)@ac[keep],
          rho_held27=st.spearmanr(score,held).statistic,rho_unmodified=st.spearmanr(score,ac).statistic)
def run():
    d=test_frame('all').reset_index(drop=True)
    new=group_sites().set_index('landmark').loc[d.landmark].reset_index()
    assert new.chrom.equals(d.chrom) and new.center.equals(d.center)
    ref=pd.read_parquet(FOLDER/'public_windows.parquet',use_threads=False)
    ip=read(TAB/'matlik_pairs.tsv').query("stage=='P21'").ip
    predictor=ref[ip].mean(axis=1).to_numpy()
    h27=arr(new,'me3')
    base27=arr(ref,'me3')
    rna=rnamatrix(d)
    rna=(rna[:,1]-rna[:,0])[:,[2,4,5,6]]
    cases={k:new.tag.eq(k).to_numpy() for k in ['both','new_only','ring_only','other']}
    cases['all']=np.ones(len(d),bool)
    a=[];slopes=[];contribution=[]
    for marker in MARKS_TO_PROBE:
        y=arr(new,marker)
        ref_y=arr(ref,marker)
        original=delta(np.log2(1+y))
        np.testing.assert_allclose(original,d[marker+'_d'],atol=1e-6)
        for code,(take,check) in enumerate([([0,1],[2,3]),([2,3],[0,1])]):
            # Estimate the H3K27me3 profile only on the two adjustment pairs, then assess different pairs.
            q=h27[:,:,take].mean(axis=2)
            evaluate=h27[:,:,check]
            held=delta(np.log2(1+evaluate))
            diff,upper,info=alphas(ref,predictor,ref_y,base27[:,:,take].mean(axis=2),marker,code)
            slopes+=info
            components={'upper':upper,'observed_gradient':diff}
            for key,v in components.items():
                component=v*q[:,:,None]
                contribution+=projected(d,y,component,cases,marker,key,code)
            grid={f'{i*10}pct':upper*(i/10) for i in range(11)}
            grid['observed_gradient']=diff
            for label,alpha in grid.items():
                signed=y-alpha*q[:,:,None]
                # Keep residuals signed. The signed log is a diagnostic transformation.
                x=np.sign(signed)*np.log2(1+abs(signed))
                if label=='0pct':np.testing.assert_allclose(delta(x),original)
                record=weighscore(d,x,evaluate,held,original,rna,marker,label,code)
                record.update(negative=float(np.mean(signed<0)),negative_ctrl=float(np.mean(signed[:,0]<0)),
                              negative_mut=float(np.mean(signed[:,1]<0)),n_negative_group=int((signed.mean(axis=2)<0).any(axis=1).sum()))
                a.append(record)
    coef=pd.DataFrame(slopes,columns=['mark','half','track','gt','n_hi','n_lo','K27_hi','K27_lo','K36_hi','K36_lo','slope','upper'])
    demo=pd.DataFrame(contribution,columns=['mark','half','method','scope','n','ctrl','mut','change','component_change','remaining','min_remaining','max_remaining'])
    tab=pd.DataFrame(a)
    write(coef,TAB/'specificity_empirical.tsv')
    write(tab,TAB/'specificity_rank.tsv')
    write(demo,TAB/'specificity_components.tsv')
    print(coef.groupby(['mark','gt'])[['K27_hi','K27_lo','K36_hi','K36_lo','slope','upper']].mean().round(4).to_string())
    print(demo[demo.scope.isin(['both','new_only'])].round(3).to_string(index=False))
    print(tab.groupby(['mark','mode'],sort=False)[['held_27','held_rna','rho_unmodified','negative','n_negative_group']].mean().round(4).to_string())
if __name__=='__main__':run()
