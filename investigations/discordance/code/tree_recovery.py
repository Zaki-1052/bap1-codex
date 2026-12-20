# investigations/discordance/code/tree_recovery.py
"""The first combined run returned 143. Recompute independently by chromosome fold."""
import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from regional_model import TAB, CROSS, TREE, prepare, features, data, trees, loss_summary
from sklearn.ensemble import HistGradientBoostingRegressor
from common import write

LOC=CROSS/'folds'
LOC.mkdir(exist_ok=True)
METHOD=['added_histone_U','added_U','added_u','added_acetylation','added_activity','added_RNA','added_architecture',
        'added_K36','added_both_U_after_early_DNA']

def setup(cohort,target):
    d=data()
    all_models,comp=features(d,'raw')
    terms=METHOD+(['added_CAC','added_both_U_after_CAC'] if target!='all_CAC_diff' else [])
    contrasts=[rec for rec in comp if rec[2] in terms]
    use={k:all_models[k] for k in sorted({s for pair in contrasts for s in pair[:2]})}
    assert target not in set(sum(use.values(),[]))
    z=prepare(d,cohort,list(dict.fromkeys(sum(use.values(),[]))),[target])
    return z,use,contrasts

def one(cohort,target,part):
    z,models,_=setup(cohort,target)
    y=z[target].to_numpy()
    fold=(z.chr_n.to_numpy()-1)%5
    test=fold==part
    out=z.loc[test,['chrom','start',target]].copy()
    for key,v in models.items():
        X=z[v].to_numpy('f8')
        model=HistGradientBoostingRegressor(max_iter=110,max_leaf_nodes=20,min_samples_leaf=100,l2_regularization=1.,
                              early_stopping=False,learning_rate=.08,random_state=2071)
        model.fit(X[~test],y[~test])
        out[key]=model.predict(X[test])
    path=LOC/f'{cohort}_{target}_{part}.pq'
    tmp=path.with_suffix('.new')
    out.to_parquet(tmp)
    pd.testing.assert_frame_equal(out,pd.read_parquet(tmp))
    tmp.replace(path)
    print('complete',cohort,target,part,len(out),len(models))

def join():
    tables=[]
    blocks=[]
    for cohort in ['all','local']:
        for target in TREE:
            z,models,comp=setup(cohort,target)
            o=pd.concat([pd.read_parquet(LOC/f'{cohort}_{target}_{part}.pq') for part in range(5)]).sort_index()
            pd.testing.assert_frame_equal(z[['chrom','start',target]],o[['chrom','start',target]])
            pred={key:o[[key]].to_numpy() for key in models}
            tab,blk=loss_summary(z,pred,[target],comp)
            gid=dict(mode='raw',cohort=cohort,method='tree')
            tables.append(tab.assign(**gid))
            blocks.append(blk.assign(**gid))
            if cohort=='all' and target=='all_CAC_diff':
                old=pd.read_parquet('logs/trees_partial/raw_all_all_CAC_diff.pq')
                pd.testing.assert_frame_equal(tab.assign(**gid).sort_values('comparison').reset_index(drop=True),old.sort_values('comparison').reset_index(drop=True))
                print('Complete block from the original run reproduced')
    t=pd.concat(tables)
    write(t,TAB/'tree_results.tsv')
    pd.concat(blocks).to_parquet(TAB/'tree_blocks.parquet',index=False)
    print(t.pivot(index=['cohort','comparison'],columns='outcome',values='delta').round(5).to_string())

if __name__=='__main__':
    if sys.argv[1]=='join':join()
    else:one(sys.argv[1],sys.argv[2],int(sys.argv[3]))
