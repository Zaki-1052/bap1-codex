# investigations/contacts/code/sensitivity.py
"""Compare the same genes across contact definitions and candidate subsets."""
from common import *
from prediction import *
from features import HOLDOUT
from scipy.stats import spearmanr
import argparse

PARS=[('adult','vc',3,v) for v in ['reg','strict','extragenic','intragenic','intergenic','upstream','downstream','interior_distance']]
PARS+=[('adult','vc',1,'reg'),('adult','raw',3,'reg'),('adult','raw',1,'reg'),('P13','vc',3,'reg')]
SUBMODELS={k:v for k,v in MODELS.items() if k in ['linear','preference','both','background','background_pref','all']}
SUBCON=[('linear','preference'),('preference','both'),('linear','both'),
        ('background','background_pref'),('background_pref','all'),('background','all')]

def assess(phase,parameters,tag):
    main=paths()
    summary=[];ranks=[];coeff=[]
    for args in parameters:
        spec='_'.join(map(str,args))
        d=paths(*args)
        assert d.index.equals(main.index)
        d=d.loc[d.audit_primary&main.audit_primary].copy()
        if phase=='pilot': d=d.loc[~d.chrom.isin(HOLDOUT)]
        print(spec,'n',len(d),'testable',d.audit_testable.gt(0).sum())
        pred,b=predict(d,phase,models=SUBMODELS)
        metrics0=metrics(pred,SUBMODELS).set_index('model')
        delta,_=compare(pred,SUBCON)
        delta['spec']=spec
        delta['n_testable']=d.loc[pred.index,'audit_testable'].gt(0).sum()
        delta['q2_baseline']=delta.model1.map(metrics0.q2)
        summary.append(delta)
        if phase!='reserved': coeff.append(b.assign(spec=spec))
        for label in ['dyn_reg_20_1000','pref_reg_20_1000_diff','linear_reg_20_1000_diff','background_quiet_20_1000_diff']:
            score=d.loc[pred.index,label]
            ranks.append([spec,label,len(pred),spearmanr(score,pred.y).statistic,
                          spearmanr(score,pred.y-pred.linear).statistic,
                          spearmanr(score,pred.y-pred.background).statistic])
    out=pd.concat(summary,ignore_index=True)
    z=pd.DataFrame(ranks,columns=['spec','metric','n','rna','after_linear','after_background'])
    print(out.pivot(index='spec',columns=['model1','model2'],values='delta_q2').round(5).to_string())
    print(z.pivot(index='spec',columns=['metric'],values='rna').round(5).to_string())
    tsv(out,f'sensitivity_{tag}_{phase}.tsv')
    tsv(z,f'sensitivity_ranks_{tag}_{phase}.tsv')
    if coeff:
        bc=pd.concat(coeff,ignore_index=True)
        tsv(bc[bc.predictor.str.startswith(('pref','dyn'))],f'sensitivity_betas_{tag}_{phase}.tsv.gz')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('phase',choices=['pilot','full','reserved'])
    ap.add_argument('tag',choices=['general','ice'])
    args=ap.parse_args()
    info()
    parameters=PARS if args.tag=='general' else [(age,'ice',k,'reg') for age in AGES for k in [1,3]]
    assess(args.phase,parameters,args.tag)
