# investigations/contacts/code/prediction.py
"""Chromosome-blocked regressions. All preprocessing depends on training folds only."""
from common import *
from features import HOLDOUT,BANDS,STUDY,feature_path
from scipy.stats import spearmanr,pearsonr
from sklearn.linear_model import Ridge
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import mean_squared_error,mean_absolute_error,r2_score
from sklearn.preprocessing import StandardScaler
import argparse

MODELS={
    'promoter':['local'],
    'linear':['local','linear'],
    'preference':['local','linear','pref'],
    'remodeling':['local','linear','dyn'],
    'both':['local','linear','pref','dyn'],
    'body':['local','linear','body'],
    'body_contacts':['local','linear','body','pref','dyn'],
    'compartment':['local','linear','body','domain'],
    'compartment_contacts':['local','linear','body','domain','pref','dyn'],
    'background':['local','linear','body','domain','background'],
    'background_pref':['local','linear','body','domain','background','pref'],
    'background_dyn':['local','linear','body','domain','background','dyn'],
    'all':['local','linear','body','domain','background','pref','dyn']}
CONTRASTS=[('promoter','linear'),('linear','preference'),('linear','remodeling'),
           ('linear','both'),('preference','both'),('remodeling','both'),
           ('linear','body'),('body','body_contacts'),('body','compartment'),
           ('compartment','compartment_contacts'),('compartment','background'),
           ('background','background_pref'),('background','background_dyn'),('background','all'),
           ('background_pref','all'),('background_dyn','all')]

def paths(age='adult',method='vc',width=3,variant='reg'):
    return pd.read_parquet(feature_path(age,method,width,variant))

def columns(d,groups):
    select=[c for c in d if c.split('_')[0] in groups]
    assert 'adult_lfc' not in select and 'P13_lfc' not in select
    assert len(select)>0 and not any('_lfc' in s for s in select)
    return select

def split(d,phase):
    chrom=d.chrom.to_numpy()
    if phase=='pilot':
        assert not d.chrom.isin(HOLDOUT).any()
    if phase=='reserved':
        h=d.chrom.isin(HOLDOUT).to_numpy()
        yield ~h,h
    elif phase in ['pilot','full']:
        for c in np.unique(chrom):
            yield chrom!=c,chrom==c
    else: raise ValueError(phase)

def regress(x,y,train,test,method='ridge'):
    if method=='ridge':
        st=StandardScaler().fit(x[train])
        a=st.transform(x[train]).clip(-6,6)
        b=st.transform(x[test]).clip(-6,6)
        model=Ridge(alpha=.02*train.sum(),solver='cholesky').fit(a,y[train])
        return model.predict(b),model.coef_
    if method=='tree':
        model=HistGradientBoostingRegressor(max_iter=100,learning_rate=.06,
            l2_regularization=1.,max_leaf_nodes=12,min_samples_leaf=65,
            early_stopping=False,random_state=8955).fit(x[train],y[train])
        return model.predict(x[test]),None
    raise ValueError(method)

def predict(d,phase='pilot',algorithm='ridge',yname='adult_lfc',models=MODELS):
    y=d[yname].to_numpy()
    assert np.isfinite(y).all()
    est=d[['name','Ensembl_ID','chrom','tss']].assign(y=y)
    coef=[]
    for label,groups in models.items():
        features=columns(d,groups)
        x=d[features].to_numpy(dtype=float)
        assert np.isfinite(x).all()
        predictions=np.full(len(d),np.nan)
        for a,b in split(d,phase):
            yhat,beta=regress(x,y,a,b,algorithm)
            predictions[b]=yhat
            if beta is not None:
                coef.extend([(label,','.join(sorted(d.chrom[b].unique())),name,v)
                             for name,v in zip(features,beta,strict=True)])
        est[label]=predictions
    if phase=='reserved': est=est.loc[d.chrom.isin(HOLDOUT)]
    assert est.notna().all().all()
    return est,pd.DataFrame(coef,columns=['model','held_out','predictor','beta'])

def metrics(est,labels):
    y=est.y.to_numpy()
    rows=[]
    for label in labels:
        z=est[label].to_numpy()
        rows.append([label,len(est),est.chrom.nunique(),r2_score(y,z),spearmanr(y,z).statistic,
                     pearsonr(y,z).statistic,mean_absolute_error(y,z),np.sqrt(mean_squared_error(y,z))])
    return pd.DataFrame(rows,columns=['model','n_genes','n_chrom','q2','rho','r','mae','rmse'])

def compare(est,contrasts,boot=3000):
    # Conditional uncertainty over held-out chromosomes. Reweight whole chromosomes,
    # keep fitted out-of-sample predictions fixed. No animal inference is implied.
    c,ix=np.unique(est.chrom,return_inverse=True)
    y=est.y.to_numpy()
    denom=np.bincount(ix,weights=(y-y.mean())**2)
    rng=np.random.default_rng(22119)
    w=rng.multinomial(len(c),np.ones(len(c))/len(c),size=boot)
    diff=[]
    per=[]
    for old,new in contrasts:
        u=(y-est[old].to_numpy())**2
        v=(y-est[new].to_numpy())**2
        gains=np.bincount(ix,weights=u-v)
        spread=(w@gains)/(w@denom)
        delta_q=gains.sum()/denom.sum()
        diff.append([old,new,len(est),delta_q,*np.quantile(spread,[.025,.975]),(gains>0).sum(),len(c)])
        per.extend([(old,new,p,int((ix==j).sum()),a,b,a/b) for j,(p,a,b) in enumerate(zip(c,gains,denom,strict=True))])
    return (pd.DataFrame(diff,columns=['model1','model2','n','delta_q2','p025','p975','chrom_better','chrom_total']),
            pd.DataFrame(per,columns=['model1','model2','chrom','n','sse_saved','sst','delta_q2']))

def vscore(d,est):
    # Unconditional and conditional rank association for visualization and context.
    rows=[]
    for c in columns(d,['pref','dyn','linear','background','domain','body','local']):
        x=d.loc[est.index,c].to_numpy()
        if np.ptp(x)==0: continue
        vals=[spearmanr(x,est.y).statistic]
        for adjustment in ['promoter','linear','body','background']:
            vals.append(spearmanr(x,est.y-est[adjustment]).statistic)
        rows.append((c,*vals))
    return pd.DataFrame(rows,columns=['predictor','rna','after_promoter','after_linear','after_body','after_background'])

def evaluate(d,phase,algorithm,label):
    if phase=='pilot': d=d.loc[~d.chrom.isin(HOLDOUT)]
    print('analyzing',label,phase,algorithm,len(d),d.chrom.nunique())
    assert d.name.is_unique
    est,beta=predict(d,phase,algorithm)
    measures=metrics(est,MODELS)
    diff,per=compare(est,CONTRASTS)
    scores=vscore(d,est)
    print(measures.round(5).to_string(index=False)); print(diff.round(5).to_string(index=False))
    print(scores.loc[scores.predictor.str.startswith(('pref','dyn','domain','background_quiet'))].round(4).to_string(index=False))
    tag='_'.join([label,phase,algorithm])
    tsv(measures,'model_'+tag+'.tsv')
    tsv(diff,'improvement_'+tag+'.tsv')
    tsv(per,'chromosomes_'+tag+'.tsv')
    tsv(scores,'associations_'+tag+'.tsv')
    tsv(est,'predictions_'+tag+'.tsv.gz')
    if len(beta): tsv(beta,'coefficients_'+tag+'.tsv.gz')
    return measures,diff

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('phase',choices=['pilot','full','reserved'])
    parser.add_argument('algorithm',choices=['ridge','tree'])
    args=parser.parse_args()
    info()
    d=paths()
    if args.phase=='full': tsv(d,'primary_gene_predictors.tsv.gz')
    evaluate(d.loc[d.audit_primary],args.phase,args.algorithm,'main')
