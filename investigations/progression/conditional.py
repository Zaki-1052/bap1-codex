# investigations/progression/conditional.py
"""Does late acetylation add information to levels at both control ages?"""
import os
os.environ['JOBLIB_MULTIPROCESSING']='0'
from data import *
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from scipy.stats import spearmanr


def measure():
    g=read(TAB/'switch_genes.tsv.gz')
    z=read(TAB/'signal_validation.tsv.gz')
    fields=['id','P20','P21ratio','P21input','P7ratio','P20inner','P20tss']
    g=g.merge(z[fields],on='id',validate='one_to_one')
    t,y=inputs('genes')
    ix=pd.Index(t.id).get_indexer(g.id)
    assert min(ix)>=0 and np.array_equal(g.id,t.id.to_numpy()[ix])
    y=y[ix]
    assert np.isfinite(y).all() and np.isfinite(g[fields[1:]]).all().all()
    for b in [1,2]:
        ctrl=y[:,[7+b,9+b]].mean(axis=1)
        mut=y[:,[11+b,13+b]].mean(axis=1)
        for j,mark in enumerate(['M','H']):
            g[f'ctrl{b}_{mark}']=ctrl[:,j]
            g[f'change{b}_{mark}']=mut[:,j]-ctrl[:,j]
    assert np.allclose((g.change1_M+g.change2_M)/2,g.adult_mc_common)
    assert np.allclose((g.change1_H+g.change2_H)/2,g.adult_hmc_common)
    return g


def run():
    data=measure()
    rows=[];increments=[];saved=[]
    base=['log_length','density','P12_mean_coverage','P12_mc_mean','P12_hmc_mean','P12_mc_common','P12_hmc_common']
    for label,ok in [('selected',data.early_class),('unselected',~data.P12_both),('all',data.id.notna())]:
        d=data[ok].reset_index(drop=True)
        chrom=d.chrom.to_numpy()
        output=d[['id','chrom']].copy()
        for b in [1,2]:
            other=3-b
            previous=base+[f'ctrl{b}_M',f'ctrl{b}_H']
            y=d[[f'change{b}_M',f'change{b}_H']].to_numpy()
            target=d[[f'change{other}_M',f'change{other}_H']].to_numpy()
            y=np.column_stack([y,y.sum(axis=1)])
            target=np.column_stack([target,target.sum(axis=1)])
            models=dict(early=base,early_P20=base+['P20'],early_P21=base+['P21ratio'],both_ages=previous,
                  ages_P20=previous+['P20'],ages_P21=previous+['P21ratio'],ages_input=previous+['P21input'],
                  ages_P7=previous+['P7ratio'],ages_second=previous+['P7ratio','P21ratio'],
                  ages_span=previous+['P20inner','P20tss'],ages_normal=previous+['d4','d8','P20','P21ratio','wt_brd'],
                  early_chrom=base+['P12_ac','P12_ub','P12_me3'],early_chrom_P20=base+['P12_ac','P12_ub','P12_me3','P20'])
            predictions={}
            for key,features in models.items():
                x=d[features].to_numpy(float)
                assert np.isfinite(x).all()
                phat=np.full_like(y,np.nan)
                for c in AUTO:
                    test=chrom==c
                    if not test.any():continue
                    model=make_pipeline(StandardScaler(),Ridge(alpha=.02*(~test).sum(),solver='cholesky'))
                    model.fit(x[~test],y[~test])
                    phat[test]=model.predict(x[test])
                assert np.isfinite(phat).all()
                predictions[key]=phat
                for j,mark in enumerate(['mc','hmc','total']):
                    resid=target[:,j]-phat[:,j]
                    score=1.-np.mean(resid**2)/np.var(target[:,j])
                    rows.append(dict(panel=label,test_batch=other,n=len(y),model=key,columns=','.join(features),
                           target=mark,q2=score,rho=spearmanr(target[:,j],phat[:,j]).statistic))
                    if key in ['early','early_P20','both_ages','ages_P20']:
                        output[f'B{other}_{mark}_{key}']=phat[:,j]
                        output[f'B{other}_{mark}_observed']=target[:,j]
            for prev,now in [('early','early_P20'),('early','early_P21'),('early_chrom','early_chrom_P20'),
                             ('early_P20','ages_P20'),('both_ages','ages_P20'),('both_ages','ages_P21'),
                             ('both_ages','ages_input'),('both_ages','ages_P7'),('both_ages','ages_normal')]:
                diff=(target-predictions[prev])**2-(target-predictions[now])**2
                positive=sum(diff[chrom==c].mean(axis=0)>0 for c in AUTO)
                for i,mark in enumerate(['mc','hmc','total']):
                    increments.append(dict(panel=label,test_batch=other,n=len(y),start=prev,full=now,target=mark,
                          q2_gain=diff[:,i].mean()/target[:,i].var(),positive=positive[i]))
        if label=='selected':saved.append(output)
    r=pd.DataFrame(rows)
    d=pd.DataFrame(increments)
    for name,t in [('conditional_scores',r),('conditional_increments',d),('conditional_predictions',pd.concat(saved))]:
        write(t,TAB/(name+'.tsv.gz'),float_format='%.10g')
    print(r.query("panel=='selected'").pivot(index='model',columns=['target','test_batch'],values='q2').round(4).to_string())
    print(d.groupby(['panel','start','full','target']).q2_gain.mean().unstack().round(4).to_string())

if __name__=='__main__':run()
