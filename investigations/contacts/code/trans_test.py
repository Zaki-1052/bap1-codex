# investigations/contacts/code/trans_test.py
"""Evaluate trans changes in held-out libraries using loci defined by cis PC1."""
from common import *
from trans_contacts import OUTPUT,KEY
from scipy.stats import rankdata,spearmanr
from itertools import product

NATIVE=['balanced_A','balanced_AoverB','raw_AoverB','balanced_activeoverdepleted','raw_activeoverdepleted',
        'balanced_B','balanced_all']
def data():
    bins=pd.read_parquet(CACHE/'pc1_bins.parquet',use_threads=False)
    b=bins.loc[bins.clean&bins.both].copy().reset_index(drop=True)
    reps=pd.read_parquet(OUTPUT/'replicates.parquet',use_threads=False)
    base=[x for x in reps if x.startswith('P13_ctrl_M1')]
    vals=np.stack([np.stack([reps[[f'{a}_{s}_{metric}' for a in AGES for s in SAMPLES]].to_numpy() for metric in NATIVE],axis=2)],axis=0)[0]
    assert np.isfinite(vals).all()
    normalized=(vals-vals.mean(axis=0))/vals.std(axis=0)
    ranks=rankdata(vals,axis=0)/len(vals)
    scores=np.concatenate([vals,normalized,ranks],axis=2)
    metrics=[p+n for p in ['','z_','rank_'] for n in NATIVE]
    x=b.merge(reps[KEY].assign(mapped_id=reps.index),how='inner',on=KEY,validate='many_to_one')
    print('25 kb originally usable',len(b),'usable with trans',len(x))
    print('switching with trans',x.flip.sum(),'unique loci',x.loc[x.flip].groupby(KEY).ngroups)
    w=x[x.flip].groupby(KEY,as_index=False).agg(pc1change=('adult_change','mean'),earlyPC1change=('P13_change','mean'))
    tsv(w.merge(reps,on=KEY,validate='one_to_one'),'trans_at_switches.tsv.gz')
    return x,scores.reshape(len(reps),4,3,len(metrics)),metrics

def aggregate(vec,idx,n):
    return np.column_stack([np.bincount(idx,weights=v)/n for v in vec.T])

def main():
    info()
    b,scores,metrics=data()
    pc1=np.stack([b[[f'{a}_{s}' for a in AGES for s in SAMPLES]].to_numpy()],axis=0)[0].reshape(len(b),4,3)
    idx=b.mapped_id.to_numpy()
    rows=[];cors=[]
    for h in product(range(3),repeat=4):
        obs=pc1[:,np.arange(4),list(h)]
        fit=np.round((pc1.sum(axis=2)-obs)/2,6)
        flip=(fit[:,0]>0)&(fit[:,2]<0)
        codes,inv,n=np.unique(idx[flip],return_inverse=True,return_counts=True)
        train=aggregate(fit[flip],inv,n)
        delta_e=train[:,1]-train[:,0]
        delta_a=train[:,3]-train[:,2]
        eval_pc=aggregate(obs[flip],inv,n)
        test=scores[codes][:,np.arange(4),list(h),:]
        val=np.concatenate([eval_pc[:,:,None],test],axis=2)
        now=['PC1',*metrics]
        de=val[:,1]-val[:,0];da=val[:,3]-val[:,2]
        for x,y,label in [(delta_a,da,'adult'),(delta_e,de,'early'),(delta_a-delta_e,da-de,'interaction')]:
            # Pearson on ranks, vectorized for all readouts.
            ranks=rankdata(np.column_stack([x,y]),axis=0)
            rho=np.corrcoef(ranks.T)[0,1:]
            cors.extend([[label,*np.add(h,1),metric,len(codes),r] for metric,r in zip(now,rho,strict=True)])
        for label,take in [('all',np.ones(len(codes),bool)),('higher',delta_a>.2),('rest',delta_a<=.2),
              ('in_A',train[:,3]>0), ('in_B',train[:,3]<0),
              ('higher_in_A',(delta_a>.2)&(train[:,3]>0))]:
            effect=val[take].mean(axis=0)
            a=effect[3]-effect[2];e=effect[1]-effect[0]
            rows.extend([[label,*np.add(h,1),metric,take.sum(),*effect[:,j],e[j],a[j],a[j]-e[j]]
                         for j,metric in enumerate(now)])
    columns=['held_young_ctrl','held_young_mut','held_adult_ctrl','held_adult_mut']
    sums=pd.DataFrame(rows,columns=['subset',*columns,'measure','n','early_ctrl','early_mut','adult_ctrl','adult_mut',
                                    'early_shift','adult_shift','interaction'])
    obs=pd.DataFrame(cors,columns=['outcome',*columns,'measure','n','spearman'])
    tab=sums.groupby(['subset','measure'],as_index=False).agg(n_min=('n','min'),n_max=('n','max'),
        early=('early_shift','mean'),adult=('adult_shift','mean'),interaction=('interaction','mean'),
        min_interaction=('interaction','min'),max_interaction=('interaction','max'))
    ctab=obs.groupby(['outcome','measure'],as_index=False).spearman.agg(['mean','min','max'])
    print(tab[tab.measure.isin(['PC1','balanced_A','balanced_AoverB','raw_AoverB','z_balanced_AoverB',
                                 'z_balanced_activeoverdepleted','balanced_all'])].round(4).to_string(index=False))
    print(ctab[ctab.measure.isin(['PC1','balanced_A','balanced_AoverB','raw_AoverB','balanced_all',
                                   'balanced_activeoverdepleted'])].round(4).to_string(index=False))
    tsv(sums,'trans_held_folds.tsv.gz');tsv(obs,'trans_correlation_folds.tsv.gz')
    tsv(tab,'trans_held_summary.tsv');tsv(ctab,'trans_correlations.tsv')
if __name__=='__main__': main()
