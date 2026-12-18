# investigations/asymmetry/scale.py
"""Estimate accuracy on unseen chromosomes for odd functions of adjacent arm measurements."""
from paired_grid import *
from direction import RESAMPLE,RINDEX
from scipy.stats import rankdata
from itertools import product
FAMILIES=['ub','ac','atac','z','zac','zub','me3','ring','k36me2','k36me3']
TARGETS=MOD+['share']
EXTRA=['rna','pc']
OPP={'A':'B','B':'A'}

def baseline_features(d,s,t,extra,families=FAMILIES):
    # Features are odd under interchange of the two arms. Means and genomic attributes
    # enter through differences of functions of the two arms, preserving the zero null.
    other=OPP[s]
    terms={}
    for k in ['nref','ncg','fraction','gc']:
        if k=='fraction':
            l=d.ncg_L/d.nref_L;r=d.ncg_R/d.nref_R
        else:
            l=d[k+'_L'];r=d[k+'_R']
        if k in ['nref','ncg']:l=np.log2(l);r=np.log2(r)
        terms[k]=(r.to_numpy(float),l.to_numpy(float))
    early=['e_sum','e_hmc','e_ub','e_ac','e_me3']
    adult=['sum','hmc']+families+extra
    for name in early+adult:
        if name in early:key=name+'_ctrl'
        else:key=name+'_'+(OPP[t] if name in ['sum','hmc'] else other)+'ctrl'
        y=d[key+'mean'].to_numpy(float)
        a=d[key].to_numpy(float)
        terms[name]=(y+a/2,y-a/2)
    features={}
    for name,(r,l) in terms.items():
        features[name]=r-l
        features[name+'_square']=r*r-l*l
    for i,j in [('sum','hmc'),('sum','gc'),('e_sum','e_hmc'),('e_sum','sum'),('sum','ac'),
                ('sum','ub'),('hmc','ub'),('sum','z'),('atac','ac'),('ub','k36me2'),('ub','me3'),
                ('ac','ub'),('ac','z'),('hmc','ac')]:
        features[i+'*'+j]=terms[i][0]*terms[j][0]-terms[i][1]*terms[j][1]
    return np.column_stack(list(features.values()))

def matrices(d,s,t,extra,extended,families=FAMILIES):
    effects=families+extra
    x=d[[k+'_'+s for k in effects]].to_numpy(float)
    y=d[[k+'_'+t for k in TARGETS]].to_numpy(float)
    if extended:
        b=baseline_features(d,s,t,extra,families)
    else:b=np.empty((len(d),0))
    m=np.column_stack([x,b,y])
    assert np.all(np.isfinite(m))
    # All candidate models use exactly the same training and scoring rows.
    # Saved sufficient statistics make chromosome leave-out fits exact and fast.
    group=d.chrom.map(RINDEX).to_numpy()
    grams=[]
    for j in range(len(AUTO)):
        z=m[group==j]
        assert 0<len(z)<len(m)
        grams.append(z.T@z)
    return effects,np.stack(grams),m,group

def leave_out(grams,nlabels,penalty=1.e-4):
    # Ridge on RMS-scaled features with regularizer as a fraction of the diagonal of X'X.
    # Omitting the intercept enforces sign reversal when arm assignment is reversed.
    ny=len(TARGETS)
    p=grams.shape[1]-ny
    ids=np.arange(nlabels)
    bas=np.arange(nlabels,p)
    targets=np.arange(p,p+ny)
    total=grams.sum(axis=0)
    tr=total[None,:,:]-grams
    denom=np.diagonal(grams,axis1=1,axis2=2)[:,p:]
    assert np.all(denom>0)
    scale=np.sqrt(np.diagonal(tr,axis1=1,axis2=2))
    assert scale.min()>0
    train=tr/(scale[:,:,None]*scale[:,None,:])
    full=np.arange(p)
    def score(pred):
        if len(pred)==0:
            return denom.copy(),np.empty((len(denom),0,ny))
        design=train[:,pred][:,:,pred]
        beta=np.linalg.solve(design+penalty*np.eye(len(pred))[None,:,:],train[:,pred][:,:,targets])
        raw=beta*(scale[:,None,targets]/scale[:,pred,None])
        both=np.concatenate([pred,targets])
        vec=np.concatenate([-raw,np.broadcast_to(np.eye(ny),(len(denom),ny,ny))],axis=1)
        ssq=np.einsum('bik,bij,bjk->bk',vec,grams[:,both][:,:,both],vec,optimize=True)
        assert ssq.min()>=-1.e-6
        return ssq,beta
    main,betas=score(full)
    base,_=score(bas)
    results=[]
    for i in ids:
        removed,_=score(full[full!=i])
        add,contrast=score(np.r_[i,bas])
        for j in range(ny):
            values=[denom[:,j],base[:,j],main[:,j],removed[:,j],add[:,j],betas[:,i,j],contrast[:,0,j]]
            results.append((i,j,np.column_stack(values)))
    return results

def validate(m,group,answer,nlabels):
    # Compare analytic error on a held chromosome to separate least squares with
    # explicitly appended ridge penalty rows. Does not use the chromosome Gram code.
    ny=len(TARGETS)
    p=m.shape[1]-ny
    held=group==0
    tr=m[~held]
    test=m[held]
    for pred,col in [(np.arange(p),2),(np.arange(1,p),3),(np.r_[0,np.arange(nlabels,p)],4)]:
        x=tr[:,pred]
        y=tr[:,p:]
        root=np.linalg.norm(x,axis=0)*.01
        b=np.linalg.lstsq(np.vstack([x,np.diag(root)]),np.vstack([y,np.zeros((len(root),ny))]),rcond=None)[0]
        sse=((test[:,p:]-test[:,pred]@b)**2).sum(0)
        expected=[a[0,col] for i,j,a in answer if i==0]
        np.testing.assert_allclose(expected,sse,rtol=5.e-7,atol=1.e-7)
    print('independent least squares passed',len(test),p)

def summarize(d,effects,answer,meta):
    rows=[];raw=[]
    for i,j,scores in answer:
        info=dict(**meta,mark=effects[i],target=TARGETS[j])
        total,base,full,removed,add,bjoint,bbase=scores.T
        n=total.sum()
        lohi=lambda x:np.quantile(RESAMPLE@x/(RESAMPLE@total),[.025,.975])
        last=removed-full
        first=base-add
        low,high=lohi(last)
        flo,fhi=lohi(first)
        rows.append(dict(**info,n=len(d),baseline=1-base.sum()/n,full=1-full.sum()/n,
            first=first.sum()/n,first_low=flo,first_high=fhi,first_sign=np.mean(bbase),last=last.sum()/n,
            last_low=low,last_high=high,last_sign=np.mean(bjoint),positive=int((last>0).sum())))
        raw.append(pd.DataFrame(scores,columns=['zero_error','base_error','full_error','omit_error','add_error','joint_coefficient','coefficient']).assign(**info,chrom=AUTO))
    return rows,raw

def marginal(d,w,extra):
    z=FAMILIES+extra+TARGETS
    names=[k+part for part in ['','_A','_B'] for k in z]
    m=d[names].to_numpy(float)
    p=np.corrcoef(m,rowvar=False)
    r=np.corrcoef(rankdata(m,axis=0),rowvar=False)
    n=len(z)
    for i,k in enumerate(z):
        row=dict(arm_kb=w,n=len(m),assay=k,split_r=p[i+n,i+2*n],split_rank=r[i+n,i+2*n])
        row.update({'r_'+u:p[i,j] for j,u in enumerate(z)})
        row.update({'rho_'+u:r[i,j] for j,u in enumerate(z)})
        yield row

def run(pilot):
    summaries=[];diagnostics=[];assoc=[]
    for w in ([25] if pilot else WIDTH):
        layers=EXTRA if w>=25 else []
        d=frames(w)
        inc=d['share_ok'].eq(1)
        if layers:inc&=d.pc_complete.eq(1)
        d=d[inc]
        assert not d.duplicated(['chrom','start']).any()
        assert ((d.end-d.start)==2000*w).all() and ((d.start%(2000*w))==0).all()
        assoc.extend(marginal(d,w,layers))
        group_stats=[]
        for s,t in product(['A','B'],repeat=2):
            for model,extra,baseline in [('marks',[],False),('adjusted',[],True)]+([('regional',EXTRA,True)] if layers else []):
                meta=dict(arm_kb=w,chip=s,dna=t,model=model)
                names,grams,m,g=matrices(d,s,t,extra,baseline)
                a=leave_out(grams,len(names))
                if w in [25,400] and s=='A' and t=='B':validate(m,g,a,len(names))
                res,diag=summarize(d,names,a,meta)
                group_stats.extend(res);diagnostics.extend(diag)
                del m,grams,g
        summaries.extend(group_stats)
        tab=pd.DataFrame(group_stats)
        print('width',w,len(d),'pairs',flush=True)
        print(tab.loc[tab.model.eq('adjusted')].pivot_table(index='mark',columns='target',values='last').round(5).to_string(),flush=True)
        del d
        gc.collect()
    if not pilot:
        write(pd.DataFrame(assoc),TAB/'grid_correlations.tsv')
        write(pd.DataFrame(summaries),TAB/'grid_prediction.tsv.gz')
        write(pd.concat(diagnostics,ignore_index=True),TAB/'grid_heldout.tsv.gz')
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--pilot',action='store_true')
    run(p.parse_args().pilot)

