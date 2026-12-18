# investigations/contacts/code/mirror_models.py
"""Does reweighting equidistant pairs add more than the same neighbors alone?"""
from common import *
from axes import forecast_cv,cohort, PC,UK,K3
from age_models import EARLY, EC, EP, CURRENT, EARLY_DNA
from mirror import mirror_file, BANDS, EARLY_MARKS, EARLY_MAP, EARLY_DNA_MAP
from prediction import compare
from scipy.stats import spearmanr
from sklearn.metrics import r2_score
import argparse

MAIN=[('P13','ice','ctrl'),('P13','ice','mut'),('adult','ice','ctrl'),('adult','ice','mut'),('P13','raw','ctrl')]
PHASES=['linear','contact','shift','null']
PAIRCON=[('linear','contact'),('linear','shift'),('linear','null'),('shift','contact'),('null','contact')]

def compare_one(q,z,covs,fields,outcomes,name):
    nuisance=[f'{k}_{b}' for b in BANDS for k in ['n','strength','heterogeneity']]
    # Equal weights and absolute exposure to Hi-C signal appear even in the baseline.
    # Compare the *same* partner variables weighted by alignment, translation and control.
    codex={part:[f'{part}_{s}_{b}' for s in fields for b in BANDS] for part in ['eq','contact','shift','null']}
    x=pd.concat([q[covs],z[nuisance+sum(codex.values(),[])]],axis=1)
    base=covs+nuisance+codex['eq']
    models={'linear':base,**{k:base+codex[k] for k in ['contact','shift','null']}}
    assert not set(outcomes).intersection(x.columns)
    y=q[outcomes].to_numpy()
    estimates=forecast_cv(x.assign(chrom=q.chrom),models,y)
    result=[]; improvements=[]; slopes=[]
    for j,key in enumerate(outcomes):
        est=pd.DataFrame({'chrom':q.chrom,'y':y[:,j],**{k:v[:,j] for k,v in estimates.items()}})
        a=est.y-est.linear
        for k in PHASES:
            result.append([name,key,k,len(q),r2_score(est.y,est[k]),spearmanr(est.y,est[k]).statistic])
        gain,_=compare(est,PAIRCON,boot=1500)
        improvements.append(gain.assign(analysis=name,outcome=key))
        if len(fields)==1:
            for k in ['contact','shift','null']:
                for col in codex[k]:
                    vals=x[col].to_numpy()
                    slopes.append([name,key,col,spearmanr(vals,est.y).statistic,spearmanr(vals,a).statistic])
    return (pd.DataFrame(result,columns=['analysis','outcome','model','n','q2','rho']),
        pd.concat(improvements,ignore_index=True),
        pd.DataFrame(slopes,columns=['analysis','outcome','predictor','raw_rho','rho_after_linear']))

def run(subject):
    age,scheme,kind=subject
    tag='_'.join(subject)
    d=cohort()
    z=pd.read_parquet(mirror_file(age,scheme,kind),use_threads=False)
    assert z.index.tolist()==d.index.tolist()
    keep=np.ones(len(d),bool)
    for band,(lo,hi) in BANDS.items(): keep&=z['n_'+band]>=(hi-lo+1)*.5
    z=z.loc[keep].copy()
    d=d.loc[keep].copy()
    print('Usable',tag,len(d))
    obs=[]; gains=[]; slopes=[]
    marks=list(EARLY_MARKS)+list(EARLY_MAP)+list(EARLY_DNA_MAP)
    specs=[
        ('early_predict',EARLY+EC+EARLY_DNA+[EP],marks,[PC,'adult_fraction_response','adult_total_response']),
        ('early_histones',EARLY+EC+EARLY_DNA+[EP],list(EARLY_MARKS),[PC,'adult_fraction_response','adult_total_response'])]
    if subject==MAIN[0]:
        specs.append(('early_Polycomb',EARLY+EC+EARLY_DNA+[EP],['eH'],[PC,'adult_fraction_response','adult_total_response']))
    for outcome in ['fraction','total']:
        for batch in [1,2]:
            for baseline,cols in [('early',EARLY+EC+EARLY_DNA+[EP]),('adjusted',CURRENT+EARLY_DNA+[EP,PC,UK,K3])]:
                cols=list(dict.fromkeys(cols))
                specs.append((f'cross_{baseline}',cols,[f'{outcome}{3-batch}'],[f'adult_{outcome}_batch{batch}']))
    for label,cols,fields,target in specs:
        m,i,s=compare_one(d,z,cols,fields,target,label)
        obs.append(m);gains.append(i);slopes.append(s)
    obs=pd.concat(obs,ignore_index=True)
    gains=pd.concat(gains,ignore_index=True)
    slopes=pd.concat(slopes,ignore_index=True)
    print(gains[(gains.model1=='linear')&(gains.model2=='contact')][['analysis','outcome','delta_q2','p025','p975','chrom_better']].round(5).to_string(index=False))
    tsv(obs,f'mirror_models_{tag}.tsv')
    tsv(gains,f'mirror_gain_{tag}.tsv')
    tsv(slopes,f'mirror_corr_{tag}.tsv')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('index',type=int,choices=range(len(MAIN)))
    args=ap.parse_args()
    info()
    run(MAIN[args.index])
