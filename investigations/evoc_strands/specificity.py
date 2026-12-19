# investigations/evoc_strands/specificity.py
"""Empirical sequence preferences, sequence-matched transcription and neighbor direction."""
from observed import *
from argparse import ArgumentParser

SAMPLES=['P12_ctrl','P12_mut','adult_ctrl','adult_mut','P12','adult','normal','mut_age','interaction']
FIELDS=['T','M','H','depth']
SCORES=['A','B','TM','D1','shift_A','shift_TM','A2','T3_loss','T3_ace','D1_HM','D1_OH','D1_UM']
MODELS={
 'original':['A','B','TM','D1','shift_A','shift_TM'],
 'maintenance':['A','B','TM','D1_HM','shift_A','shift_TM'],
 'OH':['A','B','TM','D1_OH','shift_A','shift_TM'],
 'UM':['A','B','TM','D1_UM','shift_A','shift_TM'],
 'other_A':['A2','B','TM','D1_HM','shift_A','shift_TM'],
 'cellular':['A','B','T3_loss','T3_ace','D1_HM','shift_A','shift_TM'],
 'both_external':['A2','B','T3_loss','T3_ace','D1_HM','shift_A','shift_TM']}


def load():
    d,libs,raw=extract()
    y,n=percentages(raw)
    context=pd.read_parquet(OUTPUT/'context.parquet',use_threads=False)
    profiles=read(OUTPUT/'alternative_profiles.tsv')
    np.testing.assert_array_equal(context.start,d.pos0)
    np.testing.assert_array_equal(context.chrom,d.chrom)
    np.testing.assert_array_equal(context.word,profiles.word.values[d.code])
    x=pd.DataFrame(matrix(d)[:,1:],columns=TERMS[1:])
    for k in SCORES[6:]:x[k]=profiles[k].values[d.code]
    assert x.columns.tolist()==SCORES and np.isfinite(x).all().all()
    return d,libs,context,x,y,n


def matches(k,s,sites,y,chrom):
    """Exact common strata with weight min(n1,n2). Refit on chromosome omissions.

    Positive s codes either the coding strand on plus, or the nearest
    second CpG to the right. The estimator is half the difference in
    plus-minus gaps, the mean coding-template contrast after matching.
    """
    keep=sites&(s!=0)
    g=k[keep]
    q=s[keep]
    v=y[keep]
    ch=chrom[keep]
    assert np.isfinite(v).all() and np.all(abs(q)==1)
    tags,ix=np.unique(g,return_inverse=True)
    even=ix*2+(q<0).astype(int)
    z=v.reshape(len(v),-1)
    def count(take):
        arr=np.column_stack([np.ones(take.sum()),z[take]])
        result=np.empty((len(tags)*2,arr.shape[1]))
        for j,e in enumerate(arr.T):
            result[:,j]=np.bincount(even[take],weights=e,minlength=len(result))
        return result.reshape(-1,2,arr.shape[1])
    normal=count(ch>0)
    hist=[normal]+[normal-count(ch==i) for i in range(1,20)]
    total=np.stack(hist)
    mass=total[:,:,:,0]
    use=mass.min(-1)
    weights=np.divide(use[:,:,None],mass,where=mass>0,out=np.zeros_like(mass))
    size=use.sum(1)
    if size.min()<35:return None
    out=np.einsum('bcij,bci->bij',total[:,:,:,1:],weights)/size[:,None,None]
    keep=mass[0][use[0]>0].sum(0)
    found=dict(plus=int(keep[0]),minus=int(keep[1]),common=int(size[0]),shared_strata=int((use[0]>0).sum()))
    return ((out[:,0]-out[:,1])/2).reshape(20,*v.shape[1:]),found


def fit(series,mode):
    d,libs,ctx,x,y,n=series
    q=x.to_numpy()
    support=[]
    ch=d.chrom.str[3:].astype(int).values
    test=n.min((1,2))>=1
    words=ctx.word.to_numpy()
    core=np.array([w[2:6] for w in words])
    rc={'ACGA':'TCGT','CCGA':'TCGG','CCGT':'ACGG'}
    A=x.A.to_numpy()
    actual=np.sign(A)
    alt=x.A2.to_numpy()
    quiet=(x.T3_loss.abs().values<.5)&(x.T3_ace.abs().values<.5)
    groups=['gain','loss','stable','gain_KR','gain_Aclow','background']
    density=np.digitize(ctx.count200.to_numpy(),[2,4,8,16])
    word8=d.code.to_numpy('i8')
    word4=np.array([('ACGT'.index(w[0])*4+'ACGT'.index(w[3])) for w in core])
    coding=ctx.coding.to_numpy()
    dis=ctx.neighbor.to_numpy()
    axes=defaultdict(dict)
    for screen,sex,ids in assignments(libs):
        sel=raw_sets(d,screen)
        val=y[:,ids,:,:3]
        gap=val[:,:,0]-val[:,:,1]
        dep=n[:,ids]
        # Fill no missing observations. Every test below uses the complete
        # 16-pool depth criterion before entering a model.
        dd=np.full(gap.shape[:2],np.nan)
        dd[test]=np.log2(dep[test,:,0]/dep[test,:,1])
        data=np.concatenate([gap,dd[:,:,None]],axis=2)
        assert np.isfinite(data[test]).all()
        def add(group,method,coefficient,moments):
            assert moments.shape==(20,4,4) and np.isfinite(moments).all()
            key=(group,method,coefficient)
            axes[key][screen,sex]=changes(moments.transpose(1,0,2)).transpose(1,0,2)
        for group in groups:
            base=sel[group]&test
            if mode=='slopes':
                scopes={'all':base}
                if group=='gain':
                    for title in ['expressed','intergenic','low_counts']:
                        scopes[title]=base&ctx.group.eq(title).to_numpy()
                    scopes['both_T3_weak']=base&quiet
                for part,target in scopes.items():
                    use=np.where(target)[0]
                    for formula,variables in MODELS.items():
                        if part!='all' and formula not in ['original','both_external']:continue
                        name=part+'_'+formula
                        columns=[SCORES.index(k) for k in variables]
                        a=np.column_stack([np.ones(len(use)),q[use][:,columns]])
                        b=analytic(a,data[use].reshape(len(use),-1),ch[use],check=group=='gain' and formula=='original')
                        support.append(dict(group=group,method=name,screen=screen,sex=sex,dyads=len(use),
                                            genes=ctx.ensembl.iloc[use].nunique()))
                        for k,coef in enumerate(variables):add(group,name,coef,b[:,1+k].reshape(-1,4,4))
            if mode=='sides':
                ways={'Astrong':np.where(abs(A)>=2,actual,0),
                      'A2strong':np.where(abs(alt)>=2,np.sign(alt),0),
                      'weakT3_strongA':np.where((abs(A)>=2)&quiet,actual,0)}
                for a,b in rc.items():ways[a]=np.where(core==a,1,np.where(core==b,-1,0))
                for kind,sgn in ways.items():
                    loc=np.flatnonzero(base&(sgn!=0))
                    support.append(dict(group=group,method=kind,screen=screen,sex=sex,dyads=len(loc),plus=int((sgn[loc]>0).sum())))
                    if len(loc)-np.bincount(ch[loc]).max()<50:continue
                    add(group,kind,'gap',weighted(ch[loc],data[loc]*sgn[loc,None,None]))
            if mode=='other':
                if group not in ['gain','loss','stable','background']:continue
                trials=[]
                for k in ['expressed','low_counts','intermediate']:
                    loc=base&ctx.group.eq(k).to_numpy()
                    trials.append(('gene_'+k,coding,loc))
                for offset in [(11,14),(11,),(14,),(7,8),(10,12,13,15),(16,17,18),(9,10,11,12,13,14,15)]:
                    trials.append(('distance_'+'_'.join(str(i) for i in offset),np.sign(dis),base&np.isin(abs(dis),offset)))
                for kind,sgn,incl in trials:
                    for name,words0 in [('8',word8),('4',word4),('8gc',word8+4096*density)]:
                        tag=kind+'_'+name
                        info=dict(group=group,method=tag,screen=screen,sex=sex,dyads=int(incl.sum()))
                        if not incl.any():continue
                        direct=matches(words0,sgn,incl,data,ch)
                        if direct is None:
                            support.append(dict(**info,low=True))
                            continue
                        stats,counts=direct
                        support.append(dict(**info,**counts,low=False))
                        add(group,tag,'gap',stats)
        print(mode,screen,sex,len(axes),flush=True)
    for (group,tag,coef),rows in list(axes.items()):
        if mode=='sides' and tag in ['ACGA','CCGA'] and (group,'CCGT',coef) in axes:
            additional=axes[group,'CCGT',coef]
            axes[group,tag+'_minus_CCGT',coef]={k:rows[k]-additional[k] for k in rows.keys()&additional.keys()}
    out=[]
    for key,s in axes.items():
        if len(s)!=8:continue
        z=np.stack([s[q,sex] for q in ['11','12','21','22'] for sex in 'FM']).reshape(2,2,2,20,9,4)
        avg=z.mean((0,1,2))
        hw=t.ppf(.975,18)*np.sqrt(18)*avg[1:].std(0)
        for i,dep in enumerate(SAMPLES):
            for j,field in enumerate(FIELDS):
                b=avg[0,i,j]
                row=dict(group=key[0],method=key[1],coef=key[2],effect=dep,field=field,value=b,
                         lo=b-hw[i,j],hi=b+hw[i,j])
                if dep.startswith(('adult','P12')):
                    a=z[:,:,:,0,i,j].mean(1 if dep.startswith('P12') else 0)
                    row.update(**{sex+str(2-m):a[m,l] for m in [0,1] for l,sex in enumerate('FM')})
                out.append(row)
    write(pd.DataFrame(support),OUTPUT/f'specific_{mode}_support.tsv.gz')
    result=pd.DataFrame(out)
    write(result,OUTPUT/f'specific_{mode}.tsv.gz',float_format='%.12g')
    if mode=='slopes':
        reference=read(OUTPUT/'estimates.tsv.gz')
        for g in groups:
            a=result.query("group==@g and method=='all_original' and field=='T' and coef=='A'").set_index('effect')
            r=reference.query("group==@g and rule=='all1' and field=='T' and term=='A'").set_index('contrast')
            np.testing.assert_allclose(a.loc[SAMPLES,['value','lo','hi']],r.loc[SAMPLES,['value','lo','hi']],atol=1.e-8)
        view=result.query("group=='gain' and field=='T' and coef in ['A','A2']")
    else:
        view=result.query("group=='gain' and field in ['T','M','H']")
    print(view.pivot(index=['method','field','coef'],columns='effect',values='value').round(3).to_string())


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('mode',choices=['slopes','sides','other'])
    opt=p.parse_args()
    fit(load(),opt.mode)
