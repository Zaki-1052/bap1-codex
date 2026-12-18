# investigations/long_genes/signatures.py
"""Contrasts of the same genes in independently ascertained long-transcript groups."""
from evidence import *
from scipy.optimize import minimize
from scipy.special import logsumexp,softmax

EXPRESSION=['log_length','density','normal_ex','P14_ex','P7_ex','adult_GC_defined_specificity']
STATES=['P7_diff2_vs_GCP_logFC','P14_defined_vs_diff2_logFC','adult_vs_P14_defined_logFC']
NORMAL=['d8_enh','d14_enh','d14_gene','d4_signal','d8_signal','d14_signal','wt_brd_signal','enh_touch']
FEATURES={'composition':EXPRESSION,'external':EXPRESSION+NORMAL,'external_states':EXPRESSION+NORMAL+STATES}
PRINCIPAL=['enh','gene','enh_gene','enh_supply','enh_uniform','raw_enh','PC1','distant','exons',
         'ac','atac','ub','me3','mc','hmc','total','share']


def rescale(w):
    assert (w>0).any() and (w<0).any()
    return np.maximum(0,w)/w[w>0].sum()+np.minimum(0,w)/(-w[w<0].sum())


def uniform(left,right):
    assert not np.any(left&right) and left.sum()>0 and right.sum()>0
    return np.asarray(left/left.sum()-right/right.sum())


def entropy(x,left,right):
    """Minimum sum of relative entropies, subject to common weighted means.

    The target is estimated jointly. Neither group is forced onto the other's
    support. The two multipliers have opposite signs, since means must agree.
    """
    x=np.asarray(x,float)
    l=np.asarray(left)
    r=np.asarray(right)
    assert np.isfinite(x[l|r]).all() and not np.any(l&r)
    z=(x-x[l|r].mean(axis=0))/x[l|r].std(axis=0)
    assert np.isfinite(z[l|r]).all()
    a=z[l]
    b=-z[r]
    def objective(beta):
        f=a@beta
        g=b@beta
        value=logsumexp(f)+logsumexp(g)
        grad=softmax(f)@a+softmax(g)@b
        return value,grad
    p=minimize(objective,np.zeros(x.shape[1]),method='BFGS',jac=True,options={'maxiter':2000,'gtol':1.e-8})
    if np.max(abs(p.jac))>1.e-6:
        raise ValueError(('insufficient support',p.message,p.fun,np.max(abs(p.jac))))
    w=np.zeros(len(x))
    w[l]=softmax(a@p.x)
    w[r]=-softmax(b@p.x)
    assert np.isclose(w[l].sum(),1) and np.isclose(w[r].sum(),-1) and np.isclose(abs(w).sum(),2)
    assert np.max(np.abs(w[l|r]@z[l|r]))<1.e-6
    return w


def support(w):
    return dict(n1=(w>0).sum(),n0=(w<0).sum(),ess1=1./(w[w>0]**2).sum(),ess0=1./(w[w<0]**2).sum(),
                 largest1=w.max(),largest0=-w.min())


def contrasts(t):
    g=t.panel
    ok=t.main
    L=g.eq('Brd')
    R=g.eq('Etv')
    both=L|R
    # First include every listed target with adequate contact coverage.
    alt=t.map_fraction.ge(.5)&~t.cre&~t.changed_parent&t.adult_enh_diff.notna()&t.early_enh_diff.notna()
    for name,mask in [('primary',ok),('contact_only',alt),('no_RNA',t.full_support&t.measured),
                      ('TE_ctrl10',t.full_support&t.measured&t.adult_first_baseline.ge(10)),
                      ('complete_map',ok&t.map_fraction.ge(.99)),('no_blacklist',ok&~t.artifact),
                      ('outside_enh',ok&~t.enh_touch),('outside_both',ok&~t.enh_touch&~t.lab_touch),
                      ('normal_gc',t.full_support&t.measured&t.adult_GC_defined_mean_gc_cpm.ge(10))]:
        yield name,uniform(mask&L,mask&R)
    for name,x in FEATURES.items():
        mask=ok&t[x].notna().all(axis=1)
        w=entropy(t[x].to_numpy(float),mask&L,mask&R)
        yield 'equal_'+name,uniform(mask&L,mask&R)
        yield name,w
    for name,mask in [('Brd',L),('Etv',R),('Etv_up',g.eq('Etv_up')),('both_down',g.eq('both_down')),
            ('opposite',g.eq('opposite')),('all_selected_Brd',t.brd4_loss),('all_selected_Etv',t.etv1_loss)]:
        yield name+'_vs_other',uniform(ok&mask,ok&g.eq('other'))


def check_covariates(t,design,w):
    keys=EXPRESSION+NORMAL+STATES+['d8_gene','adult_PC1_base','adult_enh_base','early_enh_base','adult_ac_base',
                    'adult_exons_base','adult_ub_base','adult_mc_base','adult_hmc_base','adult_atac_base']
    x=t[keys].to_numpy(float)
    for j,k in enumerate(keys):
        ok=np.isfinite(x[:,j])&(w!=0)
        u=rescale(w*ok)[ok]
        v=x[ok,j]
        mean1=u[u>0]@v[u>0]
        mean0=-u[u<0]@v[u<0]
        sd1=np.sqrt(u[u>0]@((v[u>0]-mean1)**2))
        sd0=np.sqrt(-u[u<0]@((v[u<0]-mean0)**2))
        yield dict(design=design,covariate=k,mean1=mean1,mean0=mean0,sd1=sd1,sd0=sd0,n1=(u>0).sum(),n0=(u<0).sum(),
                   std_difference=(mean1-mean0)/np.std(v) if np.std(v)>0 else np.nan)


def metrics(w,dx,chrom):
    # Locus uncertainty is descriptive for these weights. Chromosome omissions
    # do not refit the covariate weights or change the target contact maps.
    q=w!=0
    w,dx,chrom=w[q],dx[q],chrom[q]
    assert np.isfinite(dx).all()
    s=w@dx
    groups=pd.get_dummies(chrom).to_numpy(dtype=float)
    mass1=np.maximum(0,w)@groups
    mass0=-np.minimum(0,w)@groups
    if max(mass1.max(),mass0.max())>=1.-1e-8:
        return dict(summary=s,n_chr=groups.shape[1],min_drop=np.nan,max_drop=np.nan)
    m1=np.maximum(0,w)*dx
    m0=-np.minimum(0,w)*dx
    jack=(m1.sum()-m1@groups)/(1.-mass1)-(m0.sum()-m0@groups)/(1.-mass0)
    n=len(jack)
    hw=student.ppf(.975,n-1)*np.sqrt((n-1)/n*np.sum((jack-jack.mean())**2))
    return dict(summary=s,n_chr=n,min_drop=jack.min(),max_drop=jack.max(),chr_lo=s-hw,chr_hi=s+hw)


def score(t,assays,designs,only=None):
    effects=[]
    detail=[]
    for label,w in designs.items():
        fits={}
        for k,a in assays.items():
            if only and a.name not in only:continue
            good=a.valid&(w!=0)
            if not (w[good]>0).any() or not (w[good]<0).any():continue
            u=rescale(w*good)
            y=a.contrast(u)
            fit=a.estimate(y)
            values=metrics(u,a.change,t.chrom.to_numpy())
            assert np.isclose(values['summary'],fit['estimate'],atol=1.e-8)
            group1=np.maximum(u[good],0)@a.matrix[good]
            group0=-np.minimum(u[good],0)@a.matrix[good]
            np.testing.assert_allclose(group1-group0,y,atol=1.e-9)
            b1=a.estimate(group1)
            b0=a.estimate(group0)
            key=dict(design=label,metric=a.name,age=a.age,stage=a.stage,units=a.units)
            row=dict(**key,**fit,**support(u),**values,left=b1['estimate'],left_lo=b1['lo'],left_hi=b1['hi'],
                right=b0['estimate'],right_lo=b0['lo'],right_hi=b0['hi'])
            assert np.isclose(row['left']-row['right'],row['estimate'])
            effects.append(row)
            detail.extend(dict(**key,sample=lab,genotype=gen,group1=x,group0=z,contrast=x-z)
                          for lab,gen,x,z in zip(a.labels,a.genotype,group1,group0))
            fits.setdefault(a.name,{})[a.age]=(a,fit,u)
        for k,z in fits.items():
            if len(z)!=2:continue
            early,ye,ue=z['early']
            adult,ya,ua=z['adult']
            if not np.allclose(ue,ua):
                # Use the same genes for a direct interaction.
                ok=(w!=0)&early.valid&adult.valid
                if not (w[ok]>0).any() or not (w[ok]<0).any():continue
                ua=rescale(w*ok)
                ye=early.estimate(early.contrast(ua))
                ya=adult.estimate(adult.contrast(ua))
            estimates=interact(ye,ya)
            m=metrics(ua,adult.change-early.change,t.chrom.to_numpy())
            assert np.isclose(m['summary'],estimates['estimate'])
            effects.append(dict(design=label,metric=k,age='interaction',stage=adult.stage+'_minus_'+early.stage,
                                units=adult.units,**estimates,**support(ua),**m))
    return pd.DataFrame(effects),pd.DataFrame(detail)


def subgroups(t,a):
    rows=[]
    for name,s in a.items():
        for tag in ['Brd','Etv','Etv_up','both_down','opposite','other','main']+TAG:
            mask=(t[tag] if tag in t else t.panel.eq(tag)) & t.main & s.valid
            if mask.sum()<2:continue
            z=s.change[mask]
            fit=s.estimate(s.matrix[mask].mean(axis=0))
            rows.append(dict(metric=s.name,age=s.age,stage=s.stage,units=s.units,panel=tag,n=mask.sum(),
                 positive=(z>0).sum(),negative=(z<0).sum(),q25=np.quantile(z,.25),median=np.median(z),q75=np.quantile(z,.75),
                 **fit))
    return pd.DataFrame(rows)


def run(tag):
    t,a=assemble(tag)
    w=dict(contrasts(t))
    q=t[['gid','name','chrom','panel','main']].copy()
    for name,v in w.items():q[name]=v
    write(q,TAB/f'{tag}_weights.tsv.gz',float_format='%.12g')
    print(pd.DataFrame([dict(design=k,**support(v)) for k,v in w.items()]).round(3).to_string(index=False))
    cov=pd.DataFrame([z for name,v in w.items() for z in check_covariates(t,name,v)])
    write(cov,TAB/f'{tag}_balance.tsv.gz')
    d,l=score(t,a,w)
    write(d,TAB/f'{tag}_contrasts.tsv.gz',float_format='%.10g')
    write(l,TAB/f'{tag}_libraries.tsv.gz',float_format='%.10g')
    write(subgroups(t,a),TAB/f'{tag}_groups.tsv.gz',float_format='%.10g')
    print(d.query("metric in @PRINCIPAL and design=='primary'").pivot(index='metric',columns='age',values='estimate').round(3).to_string())
    print(d.query("metric in @PRINCIPAL and age=='adult' and design in ['primary','external','external_states','composition']").pivot(index='metric',columns='design',values='estimate').round(3).to_string())
    print(d.query("metric in @PRINCIPAL and age=='adult' and design=='external'")[['metric','estimate','lo','hi','chr_lo','chr_hi','min_drop','max_drop']].round(4).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['lab100','lab25'])
    run(p.parse_args().tag)
