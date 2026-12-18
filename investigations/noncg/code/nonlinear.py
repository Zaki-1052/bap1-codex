# investigations/noncg/code/nonlinear.py
"""Allow threshold and interaction effects in out-of-chromosome prediction."""
from heldout import *
from sklearn.ensemble import HistGradientBoostingRegressor
import sklearn

def run(method,mark):
    print('sklearn',sklearn.__version__,flush=True)
    t=build(mark)
    c=method+'_CA'
    base=models(method,'primary')['extended']
    if mark=='tile':
        # Additional depth and sequence variables, included identically on both sides.
        common=list(dict.fromkeys(base+['adult_mCG_diff','adult_hCG_diff','adult_mCG_mid','adult_hCG_mid',
                                        'pc1_ctrl','pc1_diff']+
                                   [f'{method}_{ctx}_{k}' for ctx in ['CA','CAC','CC','CTC'] for k in ['min','mean_n','assayed']]))
    else:
        common=list(dict.fromkeys(base+['pc1_ctrl','pc1_diff']))
    ca_only=[c+'_diff',c+'_diff_perkb']
    avg=[c+'_mid',c+'_mid_perkb']
    cc=[method+'_CC_diff',method+'_CC_diff_perkb',method+'_CC_mid',method+'_CC_mid_perkb']
    cac=[method+'_CAC_diff',method+'_CAC_diff_perkb',method+'_CAC_mid',method+'_CAC_mid_perkb']
    rms={k:[v for v in common if v not in x] for k,x in [
        ('noUb',['adult_ub_log','adult_ub_mid']),('noCG',CLEVEL+CG)]}
    use=eligibility(t,mark,method,'primary')
    if mark=='tile':use&=t[method+'_CAC_diff'].notna()&t[method+'_CTC_diff'].notna()
    t=t.loc[use].copy()
    fold=t.fold5.to_numpy()
    y=t.target.to_numpy(dtype=np.float64)
    designs={'reference':common,'plus_mean_CA':common+avg,'plus_CA':common+avg+ca_only,
             'plus_null':common+avg+[c+'_control',c+'_control2'],
             'plus_CC':common+cc,'plus_CAC':common+cac,'plus_CA_CAC':common+avg+ca_only+cac,
             'plus_CA_noUb':rms['noUb']+avg+ca_only,'plus_CA_noCG':rms['noCG']+avg+ca_only}
    if mark!='tile':
        designs={k:designs[k] for k in ['reference','plus_mean_CA','plus_CA','plus_null','plus_CC']}
    pairs=[(a,b) for a,b in [('reference','plus_mean_CA'),('reference','plus_CA'),('plus_mean_CA','plus_CA'),('plus_mean_CA','plus_null'),
                             ('reference','plus_CC'),('reference','plus_CAC'),('plus_CA','plus_CA_CAC'),('plus_CA_noUb','plus_CA'),('plus_CA_noCG','plus_CA')]
           if a in designs and b in designs]
    pred={}
    for key,cols in designs.items():
        print(mark,method,key,len(t),len(cols),flush=True)
        assert len(set(cols))==len(cols)
        x=t[cols].to_numpy(dtype='f8')
        assert not np.isinf(x).any()
        q=np.full(len(y),np.nan)
        for k in range(5):
            val=fold==k
            model=HistGradientBoostingRegressor(max_iter=140,max_leaf_nodes=15,min_samples_leaf=100,l2_regularization=1.,
                                               learning_rate=.08,early_stopping=False,random_state=2026)
            model.fit(x[~val],y[~val])
            q[val]=model.predict(x[val])
        assert np.isfinite(q).all()
        pred[key]=q
        print(key,1-np.sum((y-q)**2)/np.sum((y-y.mean())**2),flush=True)
    rows=[];gains=[]
    populations={'all':np.ones(len(t),bool)}
    if mark=='tile':
        populations['no_diff_GST']=(t.overlap_GST401_up+t.overlap_GST401_down==0).to_numpy()
        populations['no_GST']=((t.overlap_GST401==0)&(t.overlap_GSTbroad==0)).to_numpy()
    for pop,ix in populations.items():
        meta=dict(feature=mark,method=method,outcome='target',kind='trees',population=pop,within_bp=0)
        r,g=stats(y[ix],{key:u[ix] for key,u in pred.items()},t.loc[ix],pairs,meta,ranks=True)
        rows.extend(r);gains.extend(g)
    pd.DataFrame(rows).to_csv(OUT/f'trees_model_{method}_{mark}.tsv',sep='\t',index=False)
    pd.DataFrame(gains).to_csv(OUT/f'trees_gain_{method}_{mark}.tsv',sep='\t',index=False)
    audit=t[['row','chr','start','end','fold5','target']].copy()
    for key,x in pred.items():audit[key]=x.astype('f4')
    audit.to_parquet(BASE/f'trees_{method}_{mark}.parquet',index=False,compression='zstd')
    print(pd.DataFrame(gains).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('method',choices=METHODS)
    p.add_argument('mark',choices=['tile','GST401','GSTbroad'])
    args=p.parse_args()
    run(args.method,args.mark)
