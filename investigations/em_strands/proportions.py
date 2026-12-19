# investigations/em_strands/proportions.py
"""Do absolute A effects imply stronger fractional changes?

Project mutant strand differences onto control profiles measured in the
other sex. Derive a single attenuation factor in the random sample on other
chromosomes, then quantify residual variation in each target group.
"""
from shared import biological,jack,terms,BASE
from sides import decode,matrix,raw_sets,SPLITS,TAB,np,pd,read,write,t,analytic
from collections import defaultdict

PAIRS=[('gain','stable'),('gain','loss'),('gain_KR','gain_Aclow'),('gain_KR','gain_neither_noac'),
       ('gain_Aclow','gain_neither_noac')]


def sufficient(ch,y,x):
    # Indices 0,1 refer to control and mutant male. 2,3 are the two
    # corresponding females. Each evaluated pool differs from selection.
    m=np.column_stack([x,y])
    edges=ch.searchsorted(np.arange(1,21))
    assert edges[0]==0 and edges[-1]==len(y)
    z=np.stack([m[l:r].T@m[l:r] for l,r in zip(edges[:-1],edges[1:])])
    assert np.all(z[:,0,0]>=1)
    return z


def summary(q):
    n=q[:,0,0]
    b=terms(q[:,-4:,-4:],n)
    ctrl,mut,cross,shift=b.T[:4]
    pars=np.linalg.solve(q[:,:7,:7],q[:,:7,7:])
    a=pars[:,1,[0,2]].mean(1)
    z=pars[:,1,[1,3]].mean(1)
    assert np.min(ctrl)>0 and np.min(mut)>0
    return np.column_stack([ctrl,mut,cross,shift,a,z])


def train(z):
    # Fit a separate scale on the independent probability panel after
    # omitting the target chromosome (and, for uncertainty, one more).
    ids=np.arange(19)
    w=np.ones((20,19))
    w[1:]-=np.eye(19)
    totals=np.einsum('kc,cij->kij',w,z)
    site=(totals[:,None]-z[None]*w[:,:,None,None]).reshape(-1,*z.shape[1:])
    wt,mut,both,shift,a,b=summary(site).T
    assert a.min()>.1
    return (both/wt).reshape(20,19),(b/a).reshape(20,19),w


def calculate(z,other):
    # Retain signed residual covariance even if a near-zero estimate is
    # negative. Only normalize to a positive denominator.
    q=jack(z)
    ctrl,mut,both,shift,wt_a,mut_a=summary(q).T
    delta=mut_a-wt_a
    alpha=both/ctrl
    rms=np.sqrt(mut/ctrl)
    result=dict(C=ctrl,M=mut,cross=both,observed_change2=shift,
             profile_projection=alpha,profile_magnitude_ratio=rms,
             control_A=wt_a,mutant_A=mut_a,change_A=delta,
             projected_A=alpha*wt_a,residual_A=mut_a-alpha*wt_a)
    if wt_a.min()>.04:result['A_ratio']=mut_a/wt_a
    # Best fit using the evaluation region itself is a descriptive upper
    # estimate of the covariance captured by a single linear factor.
    result['within_residual2']=mut-both**2/ctrl
    alpha0,alpha1,w=train(other)
    per=terms(z[:,-4:,-4:],np.ones(19))
    for tag,coeff in [('profile',alpha0),('A',alpha1)]:
        error=per[None,:,1]-2*coeff*per[None,:,2]+coeff**2*per[None,:,0]
        res=(error*w).sum(1)/q[:,0,0]
        result['other_'+tag+'_residual2']=res
        if shift.min()>0:result['other_'+tag+'_fraction']=1-res/shift
        c=(z[:,1,7]+z[:,1,9])/2
        # Include all design columns in the prediction before extracting
        # its slope on A by OLS on the chosen genomic assessment sites.
        yc=(z[:,:7,7]+z[:,:7,9])/2
        np.testing.assert_array_equal(c,yc[:,1])
        xy=(w[:,:,None]*coeff[:,:,None]*yc[None]).sum(1)
        b=np.linalg.solve(q[:,:7,:7],xy[:,:,None])[:,1,0]
        result['other_'+tag+'_prediction_A']=b
        result['other_'+tag+'_remainder_A']=mut_a-b
        result['other_'+tag+'_scale']=(coeff*w*z[None,:,0,0]).sum(1)/q[:,0,0]
    if shift.min()>0:result['within_fraction']=1-result['within_residual2']/shift
    return result


def main():
    d,v,n,pct=decode()
    x=matrix(d)
    chrom=d.chrom.str[3:].to_numpy('i8')
    keep=n.min((1,2))>=3
    estimates=defaultdict(dict);storage=[]
    for screen in SPLITS:
        data=raw_sets(d,screen)
        j=2-int(screen[1])
        valid=np.flatnonzero(keep)
        y=dict(biological(v[valid],n[valid],j))['T_minus']
        matrix0={}
        for group in BASE:
            ok=data[group][valid]
            matrix0[group]=sufficient(chrom[valid][ok],y[ok],x[valid][ok])
            storage.append(dict(screen=screen,group=group,sites=ok.sum()))
        for group,z in matrix0.items():estimates[group][screen]=calculate(z,matrix0['background'])
        print(screen,len(estimates),flush=True)
    rows=[]
    average={}
    for group,splits in estimates.items():
        m=np.stack([suff for suff in [splits[k]['C'] for k in SPLITS]])
        assert m.min()>0
        valid=set.intersection(*(set(c) for c in splits.values()))
        average[group]={metric:np.stack([splits[k][metric] for k in SPLITS]) for metric in sorted(valid)}
    for a,b in PAIRS:
        average[a+'_minus_'+b]={k:v-average[b][k] for k,v in average[a].items() if k in average[b]}
    for group,data in average.items():
        for name,values in data.items():
            r=values.mean(0)
            h=t.ppf(.975,18)*np.sqrt(18)*np.std(r[1:])
            rows.append(dict(group=group,stat=name,estimate=r[0],lo=r[0]-h,hi=r[0]+h,
                        batch1=values[[1,3],0].mean(),batch2=values[[0,2],0].mean()))
    a=pd.DataFrame(rows)
    # The average of ratios above differs from the ratio of averages in
    # the original RMS table. Raw moments and slopes must be identical.
    ref=read(TAB/'side_slopes.tsv.gz')
    norms=read(TAB/'shared.tsv.gz')
    for arm in BASE:
        frame=a[a.group==arm].set_index('stat')
        for sample,tag in [('control_A','ctrl'),('mutant_A','mut'),('change_A','difference')]:
            comp=ref[(ref.group==arm)&(ref.method==tag)&(ref.rule=='all3')&ref.measure.eq('A')]
            np.testing.assert_allclose(frame.at[sample,'estimate'],comp.estimate.item(),atol=1.e-7)
        ref0=norms.query("group==@arm and response=='T_minus' and coverage=='primary' and component=='raw'").set_index('measure')
        np.testing.assert_allclose(frame.loc[['C','M','cross','observed_change2'],'estimate'],
                 ref0.loc[['C','M','shared','delta'],'value'],atol=1.e-6)
    # Compare the ratio of pooled estimates as a separate calculation,
    # including direct contrasts between these ratios.
    pooled={}
    for group,items in average.items():
        if group not in BASE:continue
        m={g:arr.mean(0) for g,arr in items.items()}
        pool={'A_ratio':m['mutant_A']/m['control_A'],'profile_magnitude_ratio':np.sqrt(m['M']/m['C']),
              'profile_projection':m['cross']/m['C']}
        if m['observed_change2'].min()>0:
            pool['within_fraction']=1-(m['M']-m['cross']**2/m['C'])/m['observed_change2']
            pool['other_profile_fraction']=1-m['other_profile_residual2']/m['observed_change2']
        pooled[group]=pool
    for x,y in PAIRS:pooled[x+'_minus_'+y]={k:v-pooled[y][k] for k,v in pooled[x].items() if k in pooled[y]}
    products=[]
    for arm,fields in pooled.items():
        for label,u in fields.items():
            w=t.ppf(.975,18)*np.sqrt(18)*u[1:].std()
            products.append(dict(group=arm,stat=label,value=u[0],lo=u[0]-w,hi=u[0]+w))
    f=pd.DataFrame(products)
    write(f,TAB/'ratios.tsv')
    write(a,TAB/'scales.tsv')
    print(f.pivot(index='group',columns='stat',values='value').round(3).to_string())


if __name__=='__main__':main()
