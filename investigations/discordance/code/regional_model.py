# investigations/discordance/code/regional_model.py
"""Compare predictable changes at 25 kb and within 1 Mb on entire chromosome holdouts."""
from pathlib import Path
import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.ensemble import HistGradientBoostingRegressor
from regions import TAB, BIG, AUTO, read, write
from regional_data import FIELDS, RNA, MARKS
CROSS=BIG/'models'
TARGETS=['adult_T','adult_share','all_CAC_diff','all_CC_diff','adult_M','adult_H',
         'adult_T_1','adult_T_2','adult_share_1','adult_share_2']
TREE=TARGETS[:3]
CONTEXT=['all','local','within100','far','outside','without_genes','marked','deep','readonly','opposite']
# Protected CAC and GST never enter the simultaneous model used to compare primary marks.
MARKS={'adult_ub':'U','P12_ub':'u','adult_ac':'A','P12_ac':'a','adult_me3':'K27','P12_me3':'k27',
       'adult_k36me2':'K36','adult_k36me3':'K36tri','adult_ring':'RING','adult_atac':'open','adult_z':'Z'}

def features(t,mode):
    base=FIELDS+['P13_meanpc','adult_meanpc']
    groups={}
    for k,tag in MARKS.items():
        alias=k.replace('_me3','_k27')
        if mode=='raw' and alias+'_raw' in t:
            base.append(alias+'_level')
            groups[tag]=[alias+'_raw']
        else:
            base.append(k+'_meanrank')
            groups[tag]=[k+'_response']
    # The amount of H3K4me3 and its change are available as deduplicated fragment counts.
    base+=['adult_k4_level']
    groups['K4']=['adult_k4_raw']
    groups['PC']=['adult_change']
    groups['earlyPC']=['P13_change']
    groups['RNA']=[k for k in RNA if not k.startswith('clear')]
    groups['RNA'].extend(['cov_mean_sq','cov_log_sq','cov_act','cov_logact','cov_size'])
    groups['histone_U']=groups['U']+groups['u']
    groups['acetylation']=groups['A']+groups['a']
    groups['activity']=groups['acetylation']+groups['open']+groups['RNA']
    groups['architecture']=groups['PC']+groups['earlyPC']
    groups['early'] = groups['a']+groups['u']+groups['k27']+groups['earlyPC']
    # Signal levels are held fixed across nested models. They include both genotypes.
    allmarks=list(dict.fromkeys(base+sum(groups.values(),[])))
    models={'all':allmarks}
    for key,remove in groups.items():
        models['no_'+key]=[f for f in allmarks if f not in remove]
    comp=[('no_'+key,'all','added_'+key) for key in groups]
    # Shared information of cross-context assay and measured histone change.
    for targetkey,more in [('early_DNA',['P12_T_ctrl','P12_T','P12_share_ctrl','P12_share']),('CAC',['all_CAC_diff'])]:
        models['no_U_'+targetkey]=models['no_histone_U']+more
        models['all_'+targetkey]=allmarks+more
        comp.extend([('no_U_'+targetkey,'all_'+targetkey,'added_both_U_after_'+targetkey),
                     ('all','all_'+targetkey,'added_'+targetkey)])
    # Age-specific ablation after P12 DNA. Make clear which marks are current.
    for key in ['U','u','A','a','earlyPC','PC','K36','K27','k27','RNA']:
        tag='all_early_DNA_no_'+key
        models[tag]=[f for f in models['all_early_DNA'] if f not in groups[key]]
        comp.append((tag,'all_early_DNA','added_'+key+'_after_P12_DNA'))
    # Exclude suspect K36me3 and use a stricter alternative without RING1B.
    models['robust']=[k for k in allmarks if k not in groups['K36tri']+groups['RING']]
    models['robust_no_U']=[k for k in models['robust'] if k not in groups['histone_U']]
    comp.append(('robust_no_U','robust','added_both_U_robust'))
    models['no_U_no_K36']=[f for f in models['no_histone_U'] if f not in groups['K36']]
    comp.append(('no_U_no_K36','no_K36','added_both_U_noK36'))
    models['activity']=base+groups['activity']
    models['activity_U']=base+groups['activity']+groups['histone_U']
    comp.append(('activity','activity_U','added_both_U_activity'))
    return models,comp

def data():
    t=pd.read_parquet(TAB/'regional.parquet',use_threads=False)
    t=t.loc[t.valid].copy()
    t['cov_mean_sq']=t.cov_mean**2
    t['cov_log_sq']=t.cov_log**2
    t['cov_act']=t.cov_mean*t.cov_change
    t['cov_logact']=t.cov_log*t.cov_logfold
    t['cov_size']=np.log1p(t.cov_count)
    assert len(t)==86553
    return t

def prepare(t,cohort,features,outputs):
    z=t
    if cohort in ['local','within100']:
        width=10**6 if cohort=='local' else 10**5
        k=[t.chrom,t.start//width]
        count=t.groupby(k).start.transform('size')
        z=t.loc[count>=(20 if width==10**6 else 3)].copy()
        use=list(dict.fromkeys(features+outputs))
        assert not z[use].isna().any(axis=None)
        z[use]-=z.groupby([z.chrom,z.start//width])[use].transform('mean')
    elif cohort=='far':
        # Separate bulk mask check uses the archived sum, outside full ATAC peaks expanded by 2 kb.
        z=t.loc[(t.full_n>=10)&t.full_fraction.notna()&t.far_CAC_diff.notna()&t.far_CC_diff.notna()].copy()
        for col,orig in zip(TARGETS[:4],['full_total','full_fraction','far_CAC_diff','far_CC_diff'],strict=True):z[col]=z[orig]
    elif cohort=='outside':
        z=t.loc[(t.full_n>=10)&t.full_fraction.notna()&t.far_CAC_diff.notna()&t.far_CC_diff.notna()&
                t.ub_outside.notna()&(t.kept_bp>=12500)].copy()
        z['adult_ub_response']=z.ub_outside
        for col,orig in zip(TARGETS[:4],['full_total','full_fraction','far_CAC_diff','far_CC_diff'],strict=True):z[col]=z[orig]
    elif cohort=='without_genes':z=t.loc[t.clear_all_0&t.cov_count.eq(0)].copy()
    elif cohort=='marked':z=t.loc[t.both&t.flip].copy()
    elif cohort=='deep':z=t.loc[(t.all_CAC_n>=400)&(t.exact_n>=100)].copy()
    elif cohort in ['all','readonly','opposite']:pass
    else:raise KeyError(cohort)
    assert z.chrom.nunique()==19
    return z.reset_index(drop=True)

def standardized_predict(z,sets,cols):
    """Leave out one chromosome. Use training-only centering and scaled ridge penalization."""
    features=list(dict.fromkeys(sum(sets.values(),[])))
    x=z[features].to_numpy(dtype='f8')
    y=z[cols].to_numpy(dtype='f8')
    assert np.isfinite(x).all() and np.isfinite(y).all()
    ids={k:np.array([features.index(v) for v in vs]) for k,vs in sets.items()}
    pred={k:np.full(y.shape,np.nan) for k in sets}
    # Covariance computed once per training set for the nested comparisons.
    for chrom in AUTO:
        flag=z.chrom.eq(chrom).to_numpy()
        tr=x[~flag]
        y0=y[~flag]
        xm=tr.mean(0)
        ym=y0.mean(0)
        X=tr-xm
        Xtest=x[flag]-xm
        gram=X.T@X
        cross=X.T@(y0-ym)
        matrix=gram+np.diag(.02*np.diag(gram))
        for key,j in ids.items():
            jj=j[gram.diagonal()[j]>1.e-8]
            b=np.linalg.solve(matrix[np.ix_(jj,jj)],cross[jj])
            estimate=Xtest[:,jj]@b+ym
            pred[key][flag]=estimate
            if chrom=='chr1' and key in ['all','no_histone_U','no_activity']:
                scaler=StandardScaler().fit(tr[:,jj])
                model=Ridge(alpha=.02*len(tr),solver='cholesky').fit(scaler.transform(tr[:,jj]),y0)
                np.testing.assert_allclose(estimate,model.predict(scaler.transform(x[flag][:,jj])),atol=2.e-6)
    return pred

def loss_summary(z,est,labels,contrast):
    ch=z.chr_n.to_numpy()
    y=z[labels].to_numpy()
    assert np.isfinite(y).all()
    obs=[]
    summary=[]
    for j,target in enumerate(labels):
        denom=np.square(y[:,j]-y[:,j].mean()).sum()
        data={}
        for nm,a in est.items():
            assert np.isfinite(a).all()
            data[nm]=np.bincount(ch,weights=np.square(y[:,j]-a[:,j]))[1:20]
        for before,after,label in contrast:
            vf=data[before]-data[after]
            d=vf.sum()/denom
            nwin=np.sum(vf>0)
            # Jackknife on the realized held-out losses. Center and refit are kept fixed.
            vy=np.bincount(ch,weights=np.square(y[:,j]-y[:,j].mean()))[1:20]
            omit=(vf.sum()-vf)/(denom-vy)
            h=2.100922*np.std(omit)*np.sqrt(18)
            summary.append([target,label,len(y),1-data[before].sum()/denom,1-data[after].sum()/denom,d,d-h,d+h,nwin])
            obs.extend([(target,label,k,va,vb,vt) for k,va,vb,vt in zip(AUTO,data[before],data[after],vy,strict=True)])
    return (pd.DataFrame(summary,columns=['outcome','comparison','n','before','after','delta','genome_lo','genome_hi','better']),
            pd.DataFrame(obs,columns=['outcome','comparison','chrom','without_sse','with_sse','sst']))

def trees(z,models,target):
    fold=(z.chr_n.to_numpy()-1)%5
    results={}
    for k,v in models.items():
        assert target not in v
        x=z[v].to_numpy('f8')
        y=z[target].to_numpy()
        out=np.full(len(y),np.nan)
        for j in range(5):
            test=fold==j
            mdl=HistGradientBoostingRegressor(max_iter=110,max_leaf_nodes=20,min_samples_leaf=100,
                l2_regularization=1.,early_stopping=False,learning_rate=.08,random_state=2071)
            mdl.fit(x[~test],y[~test])
            out[test]=mdl.predict(x[test])
        results[k]=out[:,None]
    return results

def run(mode,cohort,method):
    t=data()
    models,contrasts=features(t,mode)
    ys=TARGETS if cohort in ['all','local'] else TARGETS[:4]
    if method=='linear':batches=[ys,[x for x in ys if x!='all_CAC_diff']]
    else:
        assert method in TREE
        batches=[[method]]
    stats=[]
    blocks=[]
    used_models={}
    for j,fields in enumerate(batches):
        if method=='linear':
            # Only test cross-assay increments for other outcomes. Never feed CAC into its own prediction.
            cc=[pair for pair in contrasts if ('CAC' in pair[2])==(j==1)]
            if j==1 and cohort not in ['all','local','outside']:continue
        else:
            cc=[pair for pair in contrasts if pair[2] in ('added_histone_U','added_U','added_u','added_acetylation',
                'added_activity','added_RNA','added_architecture','added_K36','added_both_U_after_early_DNA')]
            if method!='all_CAC_diff':
                cc.extend([pair for pair in contrasts if pair[2] in ('added_CAC','added_both_U_after_CAC')])
        model_names=sorted(set([s for ab in cc for s in ab[:2]]))
        use={s:models[s] for s in model_names}
        col=list(dict.fromkeys(sum(use.values(),[])))
        assert not set(fields)&set(col)
        z=prepare(t,cohort,col,fields)
        pred=standardized_predict(z,use,fields) if method=='linear' else trees(z,use,method)
        summary,chrom=loss_summary(z,pred,fields,cc)
        if method!='linear':
            print('nonlinear',fields,summary[['comparison','delta','better']].round(4).to_string(index=False))
        stats.append(summary)
        blocks.append(chrom)
        used_models.update(use)
    stem=f'{mode}_{cohort}_{method}'
    key=dict(mode=mode,cohort=cohort,method='linear' if method=='linear' else 'tree')
    pd.concat(stats).assign(**key).to_parquet(CROSS/(stem+'.pq'),index=False)
    pd.concat(blocks).assign(**key).to_parquet(CROSS/(stem+'_blocks.pq'),index=False)
    print(stem,'complete',len(z),flush=True)

def launch(job):
    subprocess.run([sys.executable,'-u',__file__,*job],check=True)

def driver(method):
    CROSS.mkdir(exist_ok=True)
    primary=['all','local','within100','far','without_genes','marked','deep']
    if method=='linear':
        jobs=[(mode,c,method) for mode,c in product(['raw','rank'],primary)]+[('rank','outside',method)]
    elif method=='tree':
        jobs=[('raw',c,t) for c,t in product(['all','local'],TREE)]
    else:raise KeyError(method)
    with ThreadPoolExecutor(4 if method=='linear' else 3) as pool:list(pool.map(launch,jobs))
    full=pd.concat([pd.read_parquet(CROSS/('_'.join(job)+'.pq')) for job in jobs])
    write(full,TAB/f'{method}_results.tsv')
    pd.concat([pd.read_parquet(CROSS/('_'.join(job)+'_blocks.pq')) for job in jobs]).to_parquet(TAB/f'{method}_blocks.parquet',index=False)
    print(full[(full.cohort=='all')&(full['mode']=='raw')].pivot(index='comparison',columns='outcome',values='delta').round(4).to_string())
    if method=='linear':
        d=data()
        rows=[]
        for m in ['raw','rank']:
            md,t=features(d,m)
            for a,b,k in t:
                rows.append([m,k,a,b,','.join(md[a]),','.join(md[b])])
        write(pd.DataFrame(rows,columns=['mode','model','base','full','X0','X1']),TAB/'model_terms.tsv')

if __name__=='__main__':
    if len(sys.argv)>2:run(*sys.argv[1:])
    else:driver(sys.argv[1])
