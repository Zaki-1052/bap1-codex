# investigations/nanopore/summarize.py
"""Fit sequence slopes and recompute chromosome omissions jointly across overlapping lab-defined screens."""
import argparse
from collections import defaultdict
from scipy.stats import t as student
from data import np,pd,AUTO,TAB,SEQ,read,write,LABELS
from design import MICE,TECH,LAB
from moments import IDENT,METRICS,WEIGHTED,T,C,H,A,S,VERSIONS,load
from regions import SPLITS

OUTCOMES=METRICS+[WEIGHTED]
Z95=student.ppf(.975,18)
MODELS={'common':['A','B','TM','D1','gc','extra_cg'],
        'joint':['A','B','TM','TH','D1','gc','extra_cg'],
        'formation':['A','B','E1','D1','gc','extra_cg'],
        'titration':['A','B','E1','E2','D1','gc','extra_cg']}
CONTRASTS=[('loss','stable'),('gain','stable'),('loss','gain'),('gain_both','gain_neither'),
           ('gain_ac_loss','gain_ac'),('loss_ac_loss','loss_ac'),('loss_ac_loss','gain_ac_loss'),
           ('P20_high','P20_low')]
COHORT_CONTRASTS=[('adult_control','P12_control'),('adult_mutant','adult_control'),
                  ('mice','adult_control'),('CBM3','CBM2')]


def aggregate(stage):
    """Build a common row index with explicit zero contribution from chromosomes with no eligible tile."""
    metas=[]
    stats=[]
    for chrom in AUTO:
        m,a=load(stage,chrom)
        metas.append(m.set_index(IDENT))
        stats.append(a)
    index=pd.concat(metas).index.unique()
    sizes=np.zeros((len(index),2),dtype='i8')
    out={k:np.zeros((len(index),len(AUTO),*v.shape[1:])) for k,v in stats[0].items()}
    for j,mm in enumerate(metas):
        z=index.get_indexer(mm.index)
        assert (z>=0).all() and len(np.unique(z))==len(z)
        sizes[z]+=mm[['dyads','tiles']].to_numpy()
        for k,a in stats[j].items():
            out[k][z,j]=a
    records=index.to_frame(index=False)
    records[['dyads','tiles']]=sizes
    assert (records.tiles>0).all()
    for k,z in out.items():
        full=z.sum(axis=1,keepdims=True)
        out[k]=np.concatenate([full,full-z],axis=1)
    return records,out


def conditions(xx):
    return np.linalg.cond(xx)


def fit(m,kind,version):
    """Return the same set of coefficients for all groups, screens, samples and omissions in one stratum."""
    active=LABELS[:7] if kind=='strand' else LABELS[:8] if version in ['no_extra','palindrome_reduced'] else LABELS
    ncols=len(active)
    xx=m['cov'][...,:ncols,:ncols]
    xy=m['cross'][...,:ncols,:]
    tx=m['tcov'][...,:ncols,:ncols]
    if version=='palindrome_reduced':
        # This separate ac-loss sensitivity deliberately omits extra_cg in both age arms.
        # One arm has zero residual variance in full screens or when chr3 is omitted.
        assert kind=='dyad' and np.min(np.abs(m['cov'][...,-1,-1]))<1.e-8
    elif ncols<len(LABELS):assert np.max(np.abs(m['cov'][...,ncols:,ncols:]))<1.e-6
    total,tw,th=np.moveaxis(m['total'],-1,0)
    assert min(total.min(),tw.min())>0
    vals=[np.concatenate([m['ysum']/total[...,None],(th/tw)[...,None]],axis=-1)]
    assert np.max(abs(vals[0][...,H]-vals[0][...,A]-vals[0][...,C]))<1.e-8
    params=[('level','mean')]
    warnings=[]
    xvar=np.diagonal(xx,axis1=-2,axis2=-1)
    tvar=np.diagonal(tx,axis1=-2,axis2=-1)
    assert min(xvar.min(),tvar.min())>0
    marginal=np.concatenate([xy/xvar[...,None],(xy[...,C]/tvar)[...,None]],axis=-1)
    for i,label in enumerate(active):
        params.append(('marginal',label))
        vals.append(marginal[...,i,:])
    for model,names in MODELS.items():
        predictors=[a for a in names if a in active]
        ix=[LABELS.index(a) for a in predictors]
        u=xx[...,ix,:][...,:,ix]
        r=tx[...,ix,:][...,:,ix]
        cnd,tcond=conditions(u),conditions(r)
        assert np.max(cnd)<1.e6 and np.max(tcond)<1.e6,(kind,version,model,np.max(cnd),np.max(tcond))
        warnings.append(dict(kind=kind,version=version,model=model,maximum_condition=np.max(cnd),
                             maximum_weighted_condition=np.max(tcond)))
        v=xy[...,ix,:]
        b=np.linalg.solve(u,v)
        bt=np.linalg.solve(r,v[...,C,None])
        coefs=np.concatenate([b,bt],axis=-1)
        for j,name in enumerate(predictors):
            params.append((model,name))
            vals.append(coefs[...,j,:])
        if model in ['joint','titration']:
            params.append((model,'both_TET'))
            vals.append(coefs[...,2,:]+coefs[...,3,:])
        if model=='common' and kind=='strand':
            # Optional global plus/minus orientation offset. No weighted-share offset is estimated here.
            xm=m['xsum'][...,ix]
            ym=m['ysum']
            centered=u-(xm[...,None]*xm[...,None,:])/total[...,None,None]
            cy=v-(xm[...,None]*ym[...,None,:])/total[...,None,None]
            offset=np.linalg.solve(centered,cy)
            intercept=(ym-np.einsum('...i,...ij->...j',xm,offset))/total[...,None]
            for n,value in [('offset',intercept),*[(name,offset[...,j,:]) for j,name in enumerate(predictors)]]:
                params.append(('orientation',n))
                vals.append(np.concatenate([value,np.zeros_like(value[...,:1])],axis=-1))
    estimates=np.stack(vals,axis=-2)
    assert np.isfinite(estimates).all()
    assert np.max(abs(estimates[...,H]-estimates[...,A]-estimates[...,C]))<1.e-7
    # Probability coefficients are percentage points per stated score SD. Valid depth is in calls.
    scale=np.full(len(OUTCOMES),100.)
    scale[OUTCOMES.index('valid')]=1.
    return params,estimates*scale,warnings


def interval(v):
    """Average splits first, then estimate chromosome sensitivity. Never resample technical libraries as mice."""
    central=v.mean(axis=0)
    omit=central[1:]
    half=Z95*np.sqrt(18./19*np.sum((omit-omit.mean(axis=0))**2,axis=0))
    return {'value':central[0],'lo':central[0]-half,'hi':central[0]+half,
            'split_lo':v[:,0].min(axis=0),'split_hi':v[:,0].max(axis=0)}


def report(group,sample,array,params,version,kind,n,secondary=False):
    vals=interval(array)
    keys=[(m,x,y) for m,x in params for y in OUTCOMES]
    d=pd.DataFrame(keys,columns=['model','predictor','outcome'])
    for k,a in vals.items():d[k]=a.ravel()
    # Explicitly exclude fields absent from an assay or undefined on a support.
    skip={'share'} if version not in ['positive','mod5'] else set()
    if any(s in sample for s in LAB):
        skip.update(['failed','no_call','different','deleted','min_H','max_H'])
    elif sample not in ['mice_minus_adult_control']:
        skip.add('untyped')
    keep=~d.outcome.isin(skip)&~(d.outcome.eq(WEIGHTED)&d.model.eq('orientation'))
    if secondary:
        keep&=d.model.isin(['level','common','marginal','formation'])&d.predictor.isin(['mean','TM','A','E1'])
    d=d[keep]
    return d.assign(group=group,sample=sample,version=version,kind=kind,**n)


def summary(meta,params,est,version,kind):
    by={}
    counts={}
    keylist={}
    for (group,sample),ix in meta.groupby(['group','sample'],sort=False).indices.items():
        rows=meta.iloc[ix]
        order=np.argsort(rows.split.values)
        key=group,sample
        keylist[key]=rows.split.values[order].tolist()
        assert keylist[key] in [['00'],SPLITS]
        by[key]=est[ix[order]]
        counts[key]=dict(tiles_min=int(rows.tiles.min()),tiles_max=int(rows.tiles.max()),
                          dyads_min=int(rows.dyads.min()),dyads_max=int(rows.dyads.max()))
    for group in meta.group.unique():
        if (group,MICE[0]) in by:
            first,second=[(group,n) for n in MICE]
            assert counts[first]==counts[second] and keylist[first]==keylist[second]
            key=group,'mice'
            by[key]=(by[first]+by[second])/2.
            counts[key]=counts[first]
            keylist[key]=keylist[first]
        for a,b in COHORT_CONTRASTS:
            if (group,a) not in by or (group,b) not in by:continue
            assert counts[group,a]==counts[group,b] and keylist[group,a]==keylist[group,b]
            key=group,a+'_minus_'+b
            by[key]=by[group,a]-by[group,b]
            counts[key]=counts[group,a]
            keylist[key]=keylist[group,a]
    estimates=[]
    contrasts=[]
    for (group,sample),values in by.items():
        secondary='_minus_' in sample
        estimates.append(report(group,sample,values,params,version,kind,counts[group,sample],secondary=secondary))
        if sample in TECH or sample=='CBM3_minus_CBM2':continue
        for g1,g2 in CONTRASTS:
            if group!=g1 or (g2,sample) not in by:continue
            assert keylist[g1,sample]==keylist[g2,sample]
            difference=values-by[g2,sample]
            contrasts.append(report(g1+'_minus_'+g2,sample,difference,params,version,kind,{},secondary=True))
    return estimates,contrasts,by


def run(stage):
    meta,stats=aggregate(stage)
    if stage=='specificity':
        # Preserve every estimable primary group. Identify the sparse subgroup explicitly
        # rather than silently altering its specification within a jackknife replicate.
        mask=meta.version.eq('palindrome')
        singular=mask&meta.group.eq('loss_ac_loss')
        extra=mask&meta.group.eq('gain_ac_loss')
        assert singular.sum()==extra.sum()==8
        assert np.max(np.abs(stats['cov'][singular,3,-1,-1]))<1.e-8
        print('palindrome, loss_ac_loss: extra_cg not estimable across screens; see palindrome_reduced',flush=True)
        meta.loc[singular,'version']='palindrome_reduced'
        meta=pd.concat([meta,meta[extra].assign(version='palindrome_reduced')],ignore_index=True)
        stats={k:np.concatenate([v,v[extra]]) for k,v in stats.items()}
    estimates=[]
    differences=[]
    conditioning=[]
    scales=read(SEQ/'scales.tsv').pivot(index='feature',columns='method',values='sd')
    scaled=[]
    temporary={}
    for (version,kind),ix in meta.groupby(['version','kind'],sort=False).indices.items():
        key=meta.iloc[ix].reset_index(drop=True)
        params,est,warn=fit({k:s[ix] for k,s in stats.items()},kind,version)
        vals,gaps,lookup=summary(key,params,est,version,kind)
        estimates.extend(vals)
        differences.extend(gaps)
        conditioning.extend(warn)
        if version in ['primary','positive']:
            # Same physical scale (one SD of an oriented log preference) for contrasting estimands.
            for group in ['stable','gain','loss','gain_both','gain_ac_loss','loss_ac_loss']:
                for sample in ['mice',*MICE]:
                    for model,pred in [('common','TM'),('common','A'),('marginal','TM'),('formation','E1')]:
                        val=lookup[group,sample][...,params.index((model,pred)),:]
                        factor=scales.at[pred,'forward']/scales.at[pred,'primary'] if kind=='dyad' else 1.
                        temporary[version,kind,group,sample,model,pred]=val*factor
        print(stage,version,kind,'rows',len(key),'coefficients',est.shape,flush=True)
    if temporary:
        for (ver,kind,group,sample,model,pred),v in temporary.items():
            if kind!='strand' or group=='stable':continue
            cg=temporary[ver,'dyad',group,sample,model,pred]
            cg0=temporary[ver,'dyad','stable',sample,model,pred]
            ref=temporary[ver,'strand','stable',sample,model,pred]
            for name,result in [('strand_minus_dyad',v-cg),('strand_minus_dyad_vs_stable',v-cg-(ref-cg0))]:
                q=interval(result)
                for j,outcome in enumerate(OUTCOMES):
                    if outcome in ['untyped','min_H','max_H'] or (outcome=='share' and ver!='positive'):continue
                    scaled.append(dict(version=ver,group=group,sample=sample,model=model,predictor=pred,
                                       outcome=outcome,comparison=name,**{k:t[j] for k,t in q.items()}))
        write(pd.DataFrame(scaled),TAB/'scale_contrasts.tsv.gz',float_format='%.10g')
    write(meta,TAB/(stage+'_support.tsv.gz'))
    write(pd.DataFrame(conditioning),TAB/(stage+'_conditioning.tsv'))
    out=pd.concat(estimates,ignore_index=True)
    assert not out.duplicated(['group','sample','version','kind','outcome','predictor','model']).any()
    write(out,TAB/(stage+'_slopes.tsv.gz'),float_format='%.10g')
    gaps=pd.concat(differences,ignore_index=True)
    write(gaps,TAB/(stage+'_differences.tsv.gz'),float_format='%.10g')
    focus=out[(out['sample']=='mice')&(out.model=='common')&(out.predictor=='TM')]
    if len(focus):
        print(focus.pivot(index=['version','kind','group'],columns='outcome',values='value').round(3).to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=VERSIONS)
    run(parser.parse_args().stage)
