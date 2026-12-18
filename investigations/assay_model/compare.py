# investigations/assay_model/compare.py
"""Hold the autosomal tests fixed, distinguish classifier reach and effect size from p-value counts."""
import numpy as np
from pilot import *
from scipy.stats import false_discovery_control,spearmanr
import argparse
SEED=88203


def load(stage,unit,source):
    r=read(LEG/f'{stage}_{unit}.tsv.gz')
    d=r.loc[r.autosome].reset_index(names='source_idx')
    file=TAB/f'{stage}_{unit}_{source}_models.tsv.gz'
    z=read(file)
    marks={}
    for name in ['mc','hmc']:
        m=d[['source_idx','chrom','start','end','Annotation','name','analysis','num_contexts','mean_coverage']].copy()
        copied=d[name+'_delta'].to_numpy()
        m['delta']=100*copied
        m['original']=d[name+'_q']<.05
        m['binomial']=false_discovery_control(d[name+'_p'])<.05
        for method in z.method.unique():
            a=z[z.mark.eq(name)&z.method.eq(method)].set_index('source_idx').loc[d.source_idx]
            assert np.allclose(a.released_q,d[name+'_q'],atol=1.e-8)
            m[method]=a.q.to_numpy()<.05
            m[method+'_signed']=np.sign(a.estimate.to_numpy())
        if source=='exact':
            w=read(TAB/f'{stage}_{unit}_published_wald.tsv.gz')
            w=w.loc[w.mark.eq(name)].set_index('source_idx').loc[d.source_idx]
            assert w.ok.all()
            print(unit,name,'discrepancy on original autosome BH',sum(m.binomial.ne(w.q_fixed.to_numpy()<.05)),flush=True)
            m['scaled']=w.q_scaled.to_numpy()<.05
            m['scaled_signed']=np.sign(w.beta.to_numpy())
        marks[name]=m
    return marks,['original','binomial',*z.method.unique()]+(['scaled'] if source=='exact' else [])


def risks(d,test,call):
    # Genomic-block resampling with whole chromosomes. Estimate conditional
    # heterogeneity across regions, not the sampling distribution across mice.
    ix=d.Annotation.eq(test)
    ref=d.Annotation.eq('K119ub_Invariant')
    assert not np.any(ix&ref)
    flags=np.column_stack([ix&call,ix,ref&call,ref])
    one_hot=pd.get_dummies(d.chrom).to_numpy(float)
    v=one_hot.T@flags
    n,m,a,b=v.sum(axis=0)
    boot=np.random.default_rng(SEED).multinomial(v.shape[0],np.ones(len(v))/len(v),size=8000)@v
    k,t,h,g=boot.T
    delta=k/t-h/g
    amt=dict(n=int(m),events=int(n),ref_n=int(b),ref_events=int(a),risk=n/m,ref_risk=a/b,
             difference=n/m-a/b,lo=np.quantile(delta,.025),hi=np.quantile(delta,.975))
    # Report a relative-effect interval only if no draw has a zero cell.
    if min(a,b-a,n,m-n)>0:
        amt['odds_ratio']=(n/(m-n))/(a/(b-a))
        amt['risk_ratio']=(n/m)/(a/b)
        valid=(k>0)&(k<t)&(h>0)&(h<g)
        amt['draws_all_cells']=valid.mean()
        if valid.all():
            for name,values in [('odds',(k/(t-k))/(h/(g-h))),('ratio',(k/t)/(h/g))]:
                amt[name+'_lo'],amt[name+'_hi']=np.quantile(values,[.025,.975])
    return amt


def compare(stage,source):
    tables=[]
    dispersion=[]
    pairs=[]
    for unit in ['genes','peaks']:
        marks,names=load(stage,unit,source)
        print(stage,source,unit,names,flush=True)
        for name in names+['all']:
            group={}
            for mark,w in marks.items():
                selected=w[name] if name!='all' else np.ones(len(w),bool)
                group[mark]=selected
                released=w.binomial.to_numpy()
                direction=np.sign(w.delta) if name+'_signed' not in w else w[name+'_signed']
                if name+'_signed' in w:assert direction[selected].notna().all()
                label=dict(stage=stage,inputs=source,unit=unit,model=name,mark=mark)
                for subset,u in [('autosomes',np.ones(len(w),bool)),('clean',w.analysis),('large',w.num_contexts.ge(1000))]:
                    if not np.any(u):continue
                    keep=u&selected
                    calls=w.delta[keep]
                    tables.append(dict(**label,subset=subset,n=int(np.sum(u)),called=int(np.sum(keep)),
                       higher=int(np.sum(keep&(direction>0))),lower=int(np.sum(keep&(direction<0))),
                       discordant=int(np.sum(keep&(direction*np.sign(w.delta)<0))),
                       common_with_binomial=int(np.sum(keep&released)),binomial_unique=int(np.sum(u&released&~selected)),
                       middle_abs_pp=abs(calls).median(),n_gt1=int((abs(calls)>1).sum()),n_gt2=int((abs(calls)>2).sum())))
                if unit=='peaks':
                    for reg,sgn in [('K119ub_Up',1),('K119ub_Down',-1)]:
                        pairs.append(dict(**label,selection=reg,**risks(w,reg,selected&(direction==sgn))))
            both=group['mc']&group['hmc']
            mc,hmc=marks['mc'],marks['hmc']
            for i,j in product([-1,1],repeat=2):
                call=both&(mc.delta*i>0)&(hmc.delta*j>0)
                dispersion.append(dict(stage=stage,inputs=source,unit=unit,method=name,n=len(w),both=int(both.sum()),
                        sign_m=i,sign_h=j,actual_mean_signs=int(call.sum())))
    a=pd.DataFrame(tables)
    print(a.query("subset=='autosomes'")[['unit','mark','model','called','higher','lower','common_with_binomial','middle_abs_pp','n_gt1']].round(3).to_string(index=False))
    b=pd.DataFrame(pairs)
    print(b.query("mark=='mc' and selection=='K119ub_Up'")[['model','events','n','ref_events','ref_n','difference','lo','hi','odds_ratio']].round(3).to_string(index=False))
    for label,d in [('tested',a),('both',pd.DataFrame(dispersion)),('enrichment',b)]:
        write(d,TAB/f'{stage}_{source}_{label}.tsv')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['P12','adult'])
    p.add_argument('source',choices=['exact','rounded'])
    arg=p.parse_args()
    compare(arg.stage,arg.source)
