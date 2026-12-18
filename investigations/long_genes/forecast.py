# investigations/long_genes/forecast.py
"""How much of the late change can be anticipated from the early phenotype?"""
from signatures import *
from sklearn.linear_model import Ridge
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.preprocessing import StandardScaler
from scipy.stats import spearmanr
import sklearn

OUTCOMES=['share','total','mc','hmc']
EARLY=['PC1','enh','gene','ac','ub','me3','exons','share','total']
CURRENT=['PC1','enh','gene','ac','ub','me3','exons','atac']
BASE=EXPRESSION+NORMAL+['d8_gene']
TRIALS={
    'before_RNA':('prior_no_RNA','prior'),
    'before_DNA':('prior_no_DNA','prior'),
    'before_pc':('prior_no_structure','prior'),
    'before_ac':('prior_no_ac','prior'),
    'before_ub':('prior_no_ub','prior'),
    'before_me3':('prior_no_me3','prior'),
    'after_late_RNA':('plus_late_no_RNA','plus_late'),
    'after_recent_RNA':('plus_current_no_RNA','plus_current'),
    'after_recent_DNA':('plus_current_no_DNA','plus_current'),
    'late_RNA':('plus_late_no_adult_RNA','plus_late'),
    'recent_RNA':('plus_current_no_adult_RNA','plus_current'),
    'recent_pc':('plus_current_no_adult_structure','plus_current'),
    'recent_ub':('plus_current_no_adult_ub','plus_current'),
    'recent_ac':('plus_current_no_adult_ac','plus_current'),
    'prior_all':('initial','prior'),
    'recent_all':('prior','plus_current'),
    'RNA_only':('initial','initial_RNA'),
    'DNA_only':('initial','initial_DNA'),
    'reference':('sequence','reference_states'),
    'initial':('reference_states','initial')
}
SEED=57624


def specification(level='mean',rna='early_exons_diff',extra=None):
    seq=['log_length','density','common_fraction']
    reference=list(dict.fromkeys(seq+BASE+([] if extra is None else extra)))
    base=reference+[f'early_{key}_{level}' for key in EARLY]
    early=[f'early_{key}_diff' if key!='exons' else rna for key in EARLY]
    late_rna=['adult_exons_mean','adult_exons_diff']
    now=[f'adult_{key}_{k}' for key in CURRENT for k in ['mean','diff']]
    q={'sequence':seq,'reference_states':reference,'initial':base,'initial_RNA':base+[rna],
       'initial_DNA':base+early[-2:],'prior':base+early,'plus_late':base+early+late_rna,'plus_current':base+early+now}
    omit=dict(RNA=[rna],DNA=early[-2:],structure=early[:3],ac=[early[3]],ub=[early[4]],me3=[early[5]],
              adult_RNA=['adult_exons_diff'],adult_structure=['adult_PC1_diff','adult_enh_diff','adult_gene_diff'],
              adult_ub=['adult_ub_diff'],adult_ac=['adult_ac_diff'])
    for name,pair in TRIALS.items():
        less,full=pair
        if less in q:continue
        variables=omit[less.split('_no_',1)[1]]
        assert set(variables)<=set(q[full]),(name,variables)
        q[less]=[x for x in q[full] if x not in variables]
    assert all(len(vals)==len(set(vals)) for vals in q.values())
    return q


def evaluate(x,y,chrom,method):
    n=len(y)
    pred=np.full_like(y,np.nan)
    for c in AUTO:
        test=chrom==c
        if not test.any():continue
        train=~test
        # Standardize within training set only, including the four responses for multioutput trees.
        sx=StandardScaler().fit(x[train])
        sy=StandardScaler().fit(y[train])
        model=None
        if method=='ridge':model=Ridge(alpha=.01*train.sum(),solver='cholesky')
        if method=='trees':model=ExtraTreesRegressor(n_estimators=96,min_samples_leaf=10,
                            max_features=.75,n_jobs=1,random_state=SEED)
        if model is None:raise ValueError(method)
        model.fit(sx.transform(x[train]),sy.transform(y[train]))
        pred[test]=sy.inverse_transform(model.predict(sx.transform(x[test])))
    assert np.isfinite(pred).all()
    return pred


def summarize_difference(a,b,y,codes):
    # Difference in prediction errors on identical test loci, clustered by held-out chromosome.
    delta=(a-y)**2-(b-y)**2
    overall=delta.mean(axis=0)/y.var(axis=0)
    estimates=[]
    omitted=[]
    for c in AUTO:
        test=codes==c
        assert test.sum()>=5
        estimates.append(delta[test].mean(axis=0)/y[test].var(axis=0))
        omitted.append(delta[~test].mean(axis=0)/y[~test].var(axis=0))
    e=np.array(estimates)
    g=np.array(omitted)
    width=student.ppf(.975,18)*np.sqrt(18/19*np.sum((g-g.mean(axis=0))**2,axis=0))
    return overall,e,g,width


def run(t,label,method,q,target,out):
    columns=list(dict.fromkeys([k for fields in q.values() for k in fields]+list(target.values())))
    use=t.dropna(subset=columns).reset_index(drop=True)
    assert use.gid.is_unique and use.panel.eq('other').all()
    y=use[list(target.values())].to_numpy(float)
    chrom=use.chrom.to_numpy()
    shape=dict(cohort=label,method=method,n=len(y),input_n=len(t))
    print('running',shape,flush=True)
    pred={}
    summary=[]
    changes=[]
    chrstats=[]
    xx=[]
    record=use[['gid','chrom']].copy()
    for k,fields in q.items():
        x=use[fields].to_numpy(float)
        assert np.isfinite(x).all()
        xx.append(dict(**shape,model=k,p=x.shape[1],features=','.join(fields)))
        pred[k]=evaluate(x,y,chrom,method)
        for j,v in enumerate(target):
            z=pred[k][:,j]
            q2=1.-np.mean((z-y[:,j])**2)/np.var(y[:,j])
            summary.append(dict(**shape,model=k,outcome=v,q2=q2,rmse=np.mean((z-y[:,j])**2)**.5,
                               rho=spearmanr(z,y[:,j]).statistic))
            record[k+'_'+v]=z
        print(k,[round(r['q2'],3) for r in summary[-4:]],flush=True)
    chk=pd.DataFrame(summary).pivot(index='model',columns='outcome',values='q2')
    for name,(a,b) in TRIALS.items():
        diff,each,drop,width=summarize_difference(pred[a],pred[b],y,chrom)
        for j,v in enumerate(target):
            assert np.isclose(chk.loc[b,v]-chk.loc[a,v],diff[j])
            unit=dict(**shape,addition=name,base=a,full=b,outcome=v)
            changes.append(dict(**unit,q2_base=chk.loc[a,v],q2_full=chk.loc[b,v],gain=diff[j],
                             lo=diff[j]-width[j],hi=diff[j]+width[j],positive=int((each[:,j]>0).sum())))
            for i,c in enumerate(AUTO):
                chrstats.append(dict(**unit,chrom=c,count=(chrom==c).sum(),gain=each[i,j],omitted=drop[i,j]))
    for j,v in enumerate(target):record['observed_'+v]=y[:,j]
    print(pd.DataFrame(changes).pivot(index='addition',columns='outcome',values='gain').round(4).to_string(),flush=True)
    for suffix,obj in [('features',xx),('score',summary),('gain',changes),('chromosome',chrstats),('prediction',record)]:
        write(pd.DataFrame(obj),TAB/(out+'_'+suffix+'.tsv.gz'),float_format='%.10g')


def main(tag,method,regime):
    print('sklearn',sklearn.__version__,flush=True)
    t=read(TAB/(tag+'_genes.tsv.gz'))
    target={x:'adult_'+x+'_diff' for x in OUTCOMES}
    selected=t.main&t.p12_mean.ge(10)
    q=specification()
    if regime=='mean':pass
    elif regime=='control':q=specification(level='base')
    elif regime=='state':q=specification(extra=STATES)
    elif regime=='DESeq2':q=specification(rna='p12_RNA')
    elif regime=='independent':
        selected=t.full_support&t.measured&t.p12_mean.ge(10)
        # Adult RNA is needed only for comparability with late-inclusive models.
    elif regime=='expressed':
        selected=t.main&t.p12_mean.ge(100)&t.adult_mean.ge(100)
    else:raise ValueError(regime)
    t=t.loc[selected&t.panel.eq('other')].copy()
    out=f'{tag}_forecast_{regime}_{method}'
    run(t,regime,method,q,target,out)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['lab100','lab25'])
    p.add_argument('method',choices=['ridge','trees'])
    p.add_argument('regime',choices=['mean','control','DESeq2','state','independent','expressed'],nargs='+')
    a=p.parse_args()
    for k in a.regime:main(a.tag,a.method,k)
