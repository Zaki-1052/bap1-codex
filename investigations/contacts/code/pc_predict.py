# investigations/contacts/code/pc_predict.py
"""Which early measurements help predict the later PC1 response?"""
from common import *
from prediction import regress, split, compare
from scipy.stats import spearmanr
from sklearn.metrics import r2_score, roc_auc_score
import argparse

MARKS_U=['H2AK119ub','H3K27me3','H3K27ac']

def regional(d,features,radius):
    out=np.empty((len(d),features.shape[1]),dtype=float)
    for chrom,g in d.groupby('chrom',sort=False):
        center=g.start.to_numpy()
        coeff=features.loc[g.index].to_numpy(dtype=float)
        assert np.all(np.diff(center)>0)
        lo=np.searchsorted(center,center-radius)
        hi=np.searchsorted(center,center+radius,side='right')
        size=hi-lo-1
        cs=np.vstack([np.zeros(coeff.shape[1]),coeff.cumsum(axis=0)])
        result=(cs[hi]-cs[lo]-coeff)/np.maximum(1,size[:,None])
        result[size==0]=0.
        out[g.index]=result
    return pd.DataFrame(out,index=d.index,columns=[f'{c}_{radius//1000}kb' for c in features.columns])

def profile_features(d):
    z=pd.DataFrame(index=d.index)
    z['start_PC1']=d.P13_ctrl
    z['start_gene']=np.log1p(d.ntss)
    z['earlyPC_shift']=d.P13_change
    z['end_PC1']=d.adult_ctrl
    for phase,age,pcage in [('early','P12','P13'),('late','adult','adult')]:
        for k,m in enumerate(MARKS_U):
            tag=['ub','me3','ac'][k]
            pre=f'{age}_{m}_'
            z[f'{phase}State_{tag}bp']=np.log1p(d[f'{pcage}_{tag}_bp']/1000)
            z[f'{phase}State_{tag}n']=np.log1p(d[pre+'n'].fillna(0))
            z[f'{phase}State_{tag}ctrl']=d[pre+'ctrl'].fillna(0)
            z[f'{phase}Delta_{tag}']=d[pre+'fold'].fillna(0)
    allz=[z]
    for radius in [100000,500000]:
        r=regional(d,z,radius)
        r.columns=[c.replace('_','Near_',1) for c in r.columns]
        allz.append(r)
    features=pd.concat(allz,axis=1)
    assert np.isfinite(features.to_numpy()).all()
    return features

EARLY=['start','earlyState','earlyPC','earlyDelta']
ADULT=['end','lateState','lateDelta']
MODELS_PC={
    'PC1_context':['start'],
    'early_ctrl':['start','earlyState'],
    'early_ctrl_dpc':['start','earlyState','earlyPC'],
    'early':EARLY,
    'early_region':EARLY+[s+'Near' for s in EARLY],
    'local_control':['start','earlyState','end','lateState'],
    'both_local':EARLY+ADULT,
    'both_region':EARLY+ADULT+[s+'Near' for s in EARLY+ADULT],
    'early_ctrl_near':['start','earlyState','startNear','earlyStateNear'],
    'early_wo_pc':['earlyState','earlyDelta','earlyStateNear','earlyDeltaNear'],
    'late_wo_pc':['lateState','lateDelta','lateStateNear','lateDeltaNear'],
    'deltaP12_only':['earlyDelta','earlyDeltaNear'],
    'deltaAdult_only':['lateDelta','lateDeltaNear']}
CONTRASTS_PC=[('PC1_context','early_ctrl'),('early_ctrl','early_ctrl_dpc'),('early_ctrl_dpc','early'),
             ('early','early_region'),('early_ctrl','early_ctrl_near'),('early_ctrl_near','early_region'),
             ('local_control','both_local'),('both_local','both_region'),('early_region','both_region'),
             ('early_wo_pc','early_region'),('early_wo_pc','late_wo_pc')]

def fit(f,g,label,algo):
    out=g[['chrom','start','b100','P13_ctrl','P13_mut','P13_change','adult_ctrl','adult_mut','adult_change','did']].copy()
    y=g.adult_change.to_numpy(); out['y']=y
    diagnostics=[];betas=[];corr=[]
    for name,prefix in MODELS_PC.items():
        cols=[col for col in f.columns if col.split('_')[0] in prefix]
        x=f[cols].to_numpy()
        pred=np.zeros(len(y))
        for train,test in split(g,'full'):
            pred[test],beta=regress(x,y,train,test,algo)
            if beta is not None:
                ch=g.chrom[test].iloc[0]
                betas.extend([(name,ch,k,b) for k,b in zip(cols,beta,strict=True)])
        out[name]=pred
        diagnostics.append([label,name,len(g),len(cols),g.chrom.nunique(),r2_score(y,pred),
            spearmanr(y,pred).statistic,roc_auc_score(y>.2,pred),roc_auc_score(g.adult_mut>0,pred)])
    tab=pd.DataFrame(diagnostics,columns=['cohort','model','bins','p','chr','q2','rho','auc_higher','auc_in_A'])
    print(tab.round(4).to_string(index=False))
    delta,per=compare(out,CONTRASTS_PC)
    short=f'{label}_{algo}'
    tsv(out,f'pc_scores_{short}.tsv.gz')
    tsv(delta,f'pc_delta_{short}.tsv')
    tsv(per,f'pc_chrom_{short}.tsv')
    if betas:
        tsv(pd.DataFrame(betas,columns=['model','chrom','coef','effect']),f'pc_coefficients_{short}.tsv.gz')
        for c in f:
            vals=f[c].to_numpy()
            if np.ptp(vals)==0: continue
            corr.append([label,c,len(g),spearmanr(vals,y).statistic,
                         spearmanr(vals,g.did).statistic,np.mean(vals[y>.2]),np.mean(vals[y<=.2])])
        tsv(pd.DataFrame(corr,columns=['cohort','measurement','n','rho_adult','rho_interaction','higher_mean','rest_mean']),
            f'pc_early_measures_{label}.tsv')
    return tab

def main():
    info()
    p=argparse.ArgumentParser()
    p.add_argument('algo',choices=['ridge','tree'])
    args=p.parse_args()
    d=pd.read_parquet(CACHE/'pc1_bins.parquet').query('clean').reset_index(drop=True)
    f=profile_features(d)
    primary=d.both&d.flip
    pooled=(d.P13_ctrl+d.P13_mut>0)&(d.adult_ctrl+d.adult_mut<0)&d.both
    early=(d.P13_me3_bp>0)&(d.P13_ctrl>0)
    print('Cohort sizes',primary.sum(),pooled.sum(),early.sum())
    f.to_parquet(CACHE/'pc_predictors.parquet',index=False)
    tabs=[]
    for group,keep in [('switch',primary),('pooled',pooled),('early',early)]:
        tabs.append(fit(f.loc[keep],d.loc[keep],group,args.algo))
    tsv(pd.concat(tabs),f'pc_model_{args.algo}.tsv')
if __name__=='__main__': main()
