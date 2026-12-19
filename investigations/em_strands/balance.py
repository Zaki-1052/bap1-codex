# investigations/em_strands/balance.py
"""Contrast normal age groups at the same sequence and similar independent DNA.

Use the complete 8-mer, even for the reference orientation, as the
stratum and reweight on measurements from external mice or unevaluated
pools only. Independent check on what remains of the level and gap.
"""
from primary import *
from sides import raw_sets
from join import reference
from partners import proportions
from collections import defaultdict
from stratified import fit

PANEL_GROUPS=[('gain','stable'),('gain','loss'),('gain_KR','gain_Aclow'),
              ('gain_KR','gain_neither_noac'),('gain_Aclow','gain_neither_noac')]
PRED=['C','D','M']
MOUSE=['C_M','C_F','D_M','D_F']
SCORE='A'
FITS=['A','TM','A_signed','TM_signed','strong_gap','intercept']
PAIRED=['wt','mut','delta']
TERMS0=['control','control_H','difference','em_mean','em_gap','em_change','E_gap_x_A','E_gap_x_TM',
        'C_x_A','C_x_TM','C_x_gap','C_x_change','A_x_change','TM_x_change']
FIRST=['control','control_H','em_mean']
NEXT=FIRST+['em_gap','E_gap_x_A','E_gap_x_TM','C_x_A','C_x_TM','C_x_gap']
BOTH=NEXT+['difference','em_change','C_x_change','A_x_change','TM_x_change']
EXT=['He_mean','He_gap','nano_mean','nano_gap','nano_H','He_gap_x_A','nano_gap_x_A']
QUADRATIC=['control','control_H','em_mean','em_gap','difference','em_change']
NAMES=['C','M','D','C_gap','M_gap','D_gap','other_C','other_H','other_D','other_gap','other_change',
       'unfavored_D','favored_D','strength','common_mask','E_abs_gap']
FIELDS=[*NAMES,*[label+'_'+name for label in PAIRED+['delta_M','delta_F'] for name in TERMS]]


def alternate(d,ref,v,X):
    w,depth=proportions(ref['WGBS'])
    z=ref['nano'].reshape(len(v),2,2,2,-1)
    valid=(depth[:,:2].min((1,2))>=3)&ref['same_mm9']&(z[...,:3].sum(-1).min((1,2,3))>=5)
    n=z.sum(2,dtype='i4')
    t=n[...,:3].sum(-1)
    p=np.divide(100.*n[...,:2].sum(-1),t,out=np.full(t.shape,np.nan),where=t>0).mean(1)
    h=np.divide(100.*n[...,0],t,out=np.full(t.shape,np.nan),where=t>0).mean((1,2))
    e=w[:,:2].mean(1)
    y=np.column_stack([e.mean(1),e[:,0]-e[:,1],p.mean(1),p[:,0]-p[:,1],h,
                       (e[:,0]-e[:,1])*X[:,1],(p[:,0]-p[:,1])*X[:,1]])
    assert np.isfinite(y[valid]).all()
    return valid,pd.DataFrame(y,columns=EXT)


def covariates(ref,v,x,batch):
    # Both ages of the Bap1 lab's CG export are aggregated over strands.
    # At a site, the opposite adult batch consists of two pools per genotype.
    col=2-batch
    j=[8+col,10+col,12+col,14+col]
    t=ref['evo'][:,j,:]
    depth=t[:,:,2:].sum(2)
    rate=100.*t[:,:,:3]/depth[:,:,None]
    assert np.all(depth>0)
    ctrl=rate[:,:2,2].mean(1)
    H=rate[:,:2,1].mean(1)
    diff=rate[:,2:,2].mean(1)-ctrl
    em=v[:,[col,col+2]].mean(1)
    em0=em.mean(1)
    gap=em[:,0]-em[:,1]
    delta=v[:,[col+4,col+6]].mean((1,2))-em0
    a=x[:,1];tm=x[:,3]
    q=np.column_stack([ctrl,H,diff,em0,gap,delta,gap*a,gap*tm,ctrl*a,ctrl*tm,ctrl*gap,
                       ctrl*delta,a*delta,tm*delta])
    return pd.DataFrame(q,columns=TERMS0)


def moments(xs,columns):
    values=xs[columns].to_numpy(float)
    add=[k for k in QUADRATIC if k in columns]
    if add:
        sq=xs[add].to_numpy(float)
        sq=(sq-sq.mean(0))**2
        values=np.column_stack([values,sq])
    return values


def response(X,refidx,v,cov,valid):
    j=refidx-1
    observations=v[:,[j,j+2,j+4,j+6]]
    gaps=observations[:,:,0]-observations[:,:,1]
    c=observations[:,:2].mean(1)
    m=observations[:,2:].mean(1)
    a=c.mean(1);b=m.mean(1)
    ca=c[:,0]-c[:,1];mb=m[:,0]-m[:,1]
    offset=np.sign(X[:,1])
    other=cov[['control','control_H','difference','em_gap','em_change']].to_numpy()
    signal=np.column_stack([a,b,b-a,ca,mb,mb-ca,other,(b-a)-.5*offset*(mb-ca),
            (b-a)+.5*offset*(mb-ca),abs(X[:,1]),valid,abs(cov.em_gap)])
    slopes=np.column_stack([ca,mb,mb-ca,gaps[:,2]-gaps[:,0],gaps[:,3]-gaps[:,1]])
    return signal,slopes


def weighted(X,Y,S,chrom,w):
    # Weight equals zero outside the matched strata. Keep a fixed fit
    # when omitting chromosomes for the geographic uncertainty calculation.
    cuts=chrom.searchsorted(range(1,21))
    values=np.column_stack([X,S])
    s=np.column_stack([np.ones(len(Y)),Y])
    m=np.stack([(X[l:r].T*w[l:r])@values[l:r] for l,r in zip(cuts[:-1],cuts[1:])])
    terms=np.stack([w[l:r]@s[l:r] for l,r in zip(cuts[:-1],cuts[1:])])
    a=np.concatenate([m.sum(0,keepdims=True),m.sum(0)-m])
    g=np.concatenate([terms.sum(0,keepdims=True),terms.sum(0)-terms])
    assert g[:,0].min()>.5 and np.isfinite(a).all()
    beta=np.linalg.solve(a[:,:,:7],a[:,:,7:])
    np.testing.assert_allclose(beta[:,:,1]-beta[:,:,0],beta[:,:,2],atol=1.e-9)
    np.testing.assert_allclose(beta[:,:,3:].mean(2),beta[:,:,2],atol=1.e-9)
    np.testing.assert_allclose(beta[0],np.linalg.lstsq(X*np.sqrt(w[:,None]),S*np.sqrt(w[:,None]),rcond=None)[0],atol=1.e-7)
    return np.column_stack([g[:,1:]/g[:,:1],beta.transpose(0,2,1).reshape(20,-1)])


def tests(whole,special,labels):
    base=whole
    yield 'unweighted',base,[],False
    yield 'motif',base,[],True
    yield 'level',base,FIRST,True
    yield 'orientation',base,NEXT,True
    yield 'level_change',base,BOTH,True
    if labels[0]=='gain':
        common=whole&special
        yield 'shared_motif',common,[],True
        yield 'independent',common,FIRST+EXT,True
        yield 'joint',common,BOTH+EXT,True
    else:
        yield 'no_motif',base,BOTH,False


def summarize(values,fields,keys):
    results=[]
    for key,items in values.items():
        assert len(items)==4
        a=np.stack(items)
        mean=a.mean(0)
        h=t.ppf(.975,18)*np.sqrt(18)*np.std(mean[1:],axis=0)
        results.extend(dict(**dict(zip(keys,key)),endpoint=k,value=mean[0,i],lo=mean[0,i]-h[i],hi=mean[0,i]+h[i],
                 smallest=a[:,0,i].min(),largest=a[:,0,i].max()) for i,k in enumerate(fields))
    return pd.DataFrame(results)


def main():
    d,v,n,p=decode()
    x=matrix(d)
    r=reference()
    good=n.min((1,2))>=3
    special,ext=alternate(d,r,v,x)
    ch=d.chrom.str[3:].to_numpy('i8')
    assert np.min(np.diff(ch))==0
    records=[];support=[];estimates=defaultdict(list);balanced=[];saved=[]
    for screen in SPLITS:
        groups=raw_sets(d,screen)
        batch=3-int(screen[1])
        cov=pd.concat([covariates(r,v,x,batch),ext],axis=1)
        y,s=response(x,batch,v,cov,special)
        for case,base in PANEL_GROUPS:
            flag=groups[case]
            assert not np.any(flag&groups[base])
            eligible=good&(flag|groups[base])
            for name,mask,columns,strata in tests(eligible,special,(case,base)):
                ix=np.flatnonzero(mask)
                info=dict(screen=screen,test_batch=batch,case=case,other=base,model=name)
                w,diag=fit(moments(cov.iloc[ix],columns),flag[ix],d.code.values[ix] if strata else np.zeros(len(ix)))
                support.append(dict(**info,**diag))
                if diag['status']=='weak':print('limited support',info,diag,flush=True)
                if name in ['level_change','joint']:
                    ok=w.sum(0)>0
                    saved.append(pd.DataFrame(dict(**info,site=ix[ok],treated=flag[ix[ok]],weight=w.sum(0)[ok])))
                if strata:
                    a,b=[np.bincount(d.code.values[ix],weights=value,minlength=4096) for value in w]
                    assert abs(a-b).sum()<1.e-5
                outputs=[weighted(x[ix],y[ix],s[ix],ch[ix],wt) for wt in w]
                for arm,h in zip(['other','case','difference'],outputs+[outputs[1]-outputs[0]]):
                    estimates[case,base,name,arm].append(h)
                    records.append(dict(**info,arm=arm,**dict(zip(FIELDS,h[0]))))
                if name=='unweighted':
                    np.testing.assert_allclose(outputs[1][0,:len(NAMES)],y[ix[flag[ix]]].mean(0),atol=1.e-7)
            print(screen,case,base,len(records),flush=True)
    w=pd.concat(saved,ignore_index=True)
    file=W/'retained/em_strands/balance_weights.parquet'
    w.to_parquet(file,index=False,compression='zstd')
    print(file,file.stat().st_size,hash_file(file))
    a=summarize(estimates,FIELDS,['case','other','model','arm'])
    write(pd.DataFrame(records),TAB/'balance_screens.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(support),TAB/'balance_support.tsv')
    write(a,TAB/'balance.tsv.gz',float_format='%.12g')
    old=read(TAB/'side_slopes.tsv.gz')
    checked=0
    for row in a.query("model=='unweighted' and arm=='difference' and endpoint=='delta_A'").itertuples():
        label=row.case+'_minus_'+row.other
        prior=old[(old.group==label)&(old.measure=='A')&(old.method=='difference')&(old.rule=='all3')]
        if len(prior):
            np.testing.assert_allclose(row.value,prior.estimate.item(),atol=1.e-8)
            checked+=1
    assert checked==len(PANEL_GROUPS)
    print(a.query("arm=='difference' and endpoint in ['C','D','wt_A','mut_A','delta_A','delta_TM','delta_M_A','delta_F_A','other_D','other_gap']").pivot(
          index=['case','other','model'],columns='endpoint',values='value').round(3).to_string())


if __name__=='__main__':main()
