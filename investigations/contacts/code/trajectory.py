# investigations/contacts/code/trajectory.py
"""Test developmental PC1 shifts with controls reserved from trajectory selection."""
from common import *
from itertools import combinations, product
from scipy.spatial import cKDTree
from scipy.stats import t

LABELS=list(combinations(range(6),3))
SELECT=list(combinations(range(6),2))
FOLDS={k:[(SELECT.index(tuple(i for i in v if i!=h)),h) for h in v] for k,v in enumerate(LABELS)}
SCALES=['PC1','rank']
CLASSES=['AB_both','AB_exact','AB_never','AB_matched','AB_comparator','AB_difference','BA_both','BA_never',
         'AA_both','AA_never','BB_both','BB_never']
NC=19

def matrices(d):
    groups=[d[[f'{age}_{s}' for s in SAMPLES]].to_numpy(dtype=float) for age in AGES]
    ranks=[pd.DataFrame(z).groupby(d.chrom).rank(pct=True,method='average').to_numpy() for z in groups]
    return np.stack(groups),np.stack(ranks)

def nearest(x,chrom,sel,other,threshold=.15):
    """Match age-specific control values within chromosome. Controls may repeat."""
    cases=[];refs=[]
    for j in range(NC):
        q=np.flatnonzero(sel&(chrom==j)); r=np.flatnonzero(other&(chrom==j))
        if not len(r) or not len(q): continue
        tree=cKDTree(x[r])
        dist,idx=tree.query(x[q],distance_upper_bound=threshold,k=1)
        keep=np.isfinite(dist)
        cases.append(q[keep]); refs.append(r[idx[keep]])
    return np.concatenate(cases),np.concatenate(refs)

def selection(x,chrom,both,shared,never):
    # Cases and controls for the marked-vs-never-marked comparison.
    ab=(x[:,0]>0)&(x[:,1]<0)
    take=ab&both
    pair,matched=nearest(x,chrom,take,ab&never)
    return dict(AB_both=np.flatnonzero(take),AB_exact=np.flatnonzero(ab&shared),AB_never=np.flatnonzero(ab&never),
        AB_matched=pair,AB_comparator=matched,AB_difference=pair,
        BA_both=np.flatnonzero((x[:,0]<0)&(x[:,1]>0)&both),
        BA_never=np.flatnonzero((x[:,0]<0)&(x[:,1]>0)&never),
        AA_both=np.flatnonzero((x[:,0]>0)&(x[:,1]>0)&both),
        AA_never=np.flatnonzero((x[:,0]>0)&(x[:,1]>0)&never),
        BB_both=np.flatnonzero((x[:,0]<0)&(x[:,1]<0)&both),
        BB_never=np.flatnonzero((x[:,0]<0)&(x[:,1]<0)&never))

def interaction_ci(values):
    # Four means from independent groups of three observed libraries. Standard error
    # and Welch-Satterthwaite interval for the contrast (age × genotype).
    y=values.reshape(2,2,3)
    v=y.var(axis=2,ddof=1)/3
    df=v.sum()**2/((v**2).sum()/2)
    des=y.mean(axis=2)
    e,a=des[:,1]-des[:,0]
    r=t.ppf(.975,df)*np.sqrt(v.sum())
    return [e,a,a-e,a-e-r,a-e+r,df]

def main():
    info()
    d=pd.read_parquet(CACHE/'pc1_bins.parquet').query('clean').reset_index(drop=True)
    chrom=d.chrom.str[3:].astype(int).to_numpy()-1
    marked=d.both.to_numpy(); shared=d.shared.to_numpy(); never=d.never.to_numpy()
    pc,rank=matrices(d)
    # First two axes of the cache index the two selected controls per age.
    # The remaining axes index cohort, measurement, timepoint and library.
    measures=['PC1','rank','A_fraction']
    summary=np.zeros((15,15,len(CLASSES),3,2,6))
    details=[]; bychrom=[]; matchcheck=[]; records=[]
    pc_means=np.stack([pc[:,:,list(pair)].mean(axis=2) for pair in SELECT])
    for se,sa in product(range(15),repeat=2):
        x=np.column_stack([pc_means[se,0],pc_means[sa,1]])
        sel=selection(x,chrom,marked,shared,never)
        actual=se in [u for u,_ in FOLDS[0]] and sa in [u for u,_ in FOLDS[0]]
        if actual:
            he=next(h for u,h in FOLDS[0] if u==se)
            ha=next(h for u,h in FOLDS[0] if u==sa)
            xx=x[sel['AB_matched']]-x[sel['AB_comparator']]
            matchcheck.append([he+1,ha+1,len(sel['AB_both']),len(xx),len(np.unique(sel['AB_comparator'])),
                               *xx.mean(axis=0),*np.abs(xx).mean(axis=0),np.max(np.abs(xx))])
            # Keep the actual assignments, including duplicates across folds.
            q=sel['AB_matched'];r=sel['AB_comparator']
            records.append(pd.DataFrame({'held_P13':he+1,'held_adult':ha+1,'chrom':d.chrom.to_numpy()[q],
                'case_start':d.start.to_numpy()[q],'comparison_start':d.start.to_numpy()[r],
                'case_early':x[q,0],'case_adult':x[q,1],'comparison_early':x[r,0],'comparison_adult':x[r,1]}))
        for i,label in enumerate(CLASSES):
            if label=='AB_difference':
                summary[se,sa,i]=summary[se,sa,CLASSES.index('AB_matched')]-summary[se,sa,CLASSES.index('AB_comparator')]
            else:
                z=pc[:,sel[label],:]
                summary[se,sa,i]=[z.mean(axis=1),rank[:,sel[label],:].mean(axis=1),(z>0).mean(axis=1)]
            if actual:
                y=summary[se,sa,i]
                for m,metric in enumerate(measures):
                    early=y[m,0];adult=y[m,1]
                    delta_e=early[3:].mean()-early[he]
                    delta_a=adult[3:].mean()-adult[ha]
                    details.append([label,metric,he+1,ha+1,len(sel[label]),
                                  early[he],*early[3:],adult[ha],*adult[3:],delta_e,delta_a,delta_a-delta_e])
                idx=sel[label]
                pe=pc[0,idx,3:].mean(axis=1)-pc[0,idx,he]
                pa=pc[1,idx,3:].mean(axis=1)-pc[1,idx,ha]
                if label=='AB_difference':
                    r=sel['AB_comparator']
                    pe-=pc[0,r,3:].mean(axis=1)-pc[0,r,he]
                    pa-=pc[1,r,3:].mean(axis=1)-pc[1,r,ha]
                nc=np.bincount(chrom[idx],minlength=NC)
                ec=np.bincount(chrom[idx],weights=pe,minlength=NC)
                ac=np.bincount(chrom[idx],weights=pa,minlength=NC)
                bychrom.extend([[label,he+1,ha+1,j+1,nc[j],ec[j],ac[j]] for j in range(NC)])
    fold=pd.DataFrame(details,columns=['class','measure','held_P13','held_adult','n',
        'P13_holdout','P13_mut1','P13_mut2','P13_mut3','adult_holdout','adult_mut1','adult_mut2','adult_mut3',
        'early_shift','adult_shift','interaction'])
    tsv(fold,'crossfit_folds.tsv')
    tsv(pd.DataFrame(matchcheck,columns=['held_P13','held_adult','n_target','matched','unique_comparisons',
        'early_bias','adult_bias','early_mae','adult_mae','max_error']),'crossfit_matching.tsv')
    tsv(pd.concat(records),'crossfit_pairs.tsv.gz')
    bychrom=pd.DataFrame(bychrom,columns=['class','held_P13','held_adult','chrom','n','sum_early','sum_adult'])
    tsv(bychrom,'crossfit_chromosomes.tsv')
    # Calibrate each trajectory against all 20x20 genotype permutations, repeating
    # control selection for every label assignment. This is a sharp no-effect null.
    perm=np.zeros((20,20,len(CLASSES),3,3))
    for e,a in product(range(20),repeat=2):
        me=list(set(range(6))-set(LABELS[e]));ma=list(set(range(6))-set(LABELS[a]))
        effects=[]
        for (se,he),(sa,ha) in product(FOLDS[e],FOLDS[a]):
            y=summary[se,sa]
            d0=y[:,:,0,:][:,:,me].mean(axis=2)-y[:,:,0,he]
            d1=y[:,:,1,:][:,:,ma].mean(axis=2)-y[:,:,1,ha]
            effects.append(np.stack([d0,d1,d1-d0],axis=2))
        perm[e,a]=np.mean(effects,axis=0)
    outputs=[];perms=[]
    for i,label in enumerate(CLASSES):
        mat=bychrom[bychrom['class'].eq(label)].sort_values(['held_P13','held_adult','chrom'])
        rng=np.random.default_rng(92849)
        w=rng.multinomial(NC,np.ones(NC)/NC,size=3000)
        cnt=mat.n.to_numpy().reshape(9,NC)
        denom=w@cnt.T
        bs=((w@mat.sum_early.to_numpy().reshape(9,NC).T)/denom,
            (w@mat.sum_adult.to_numpy().reshape(9,NC).T)/denom)
        for m,metric in enumerate(measures):
            this=fold[fold['class'].eq(label)&fold.measure.eq(metric)]
            for h,name in enumerate(['early_shift','adult_shift','interaction']):
                stats=perm[:,:,i,m,h]
                null=(stats[:,0],stats[0,:],stats.ravel())[h]
                obs=stats[0,0]
                np.testing.assert_allclose(obs,this[name].mean(),atol=1e-12)
                interval=[np.nan,np.nan]
                if metric=='PC1':
                    interval=np.quantile([*bs,bs[1]-bs[0]][h].mean(axis=1),[.025,.975])
                outputs.append([label,metric,name,this.n.min(),this.n.max(),obs,this[name].min(),this[name].max(),
                        *interval,len(null),int((null>=obs-1e-10).sum()),int((null<=obs+1e-10).sum()),
                        int((np.abs(null)>=abs(obs)-1e-10).sum())])
            perms.extend([[label,metric,'_'.join(map(str,LABELS[e])),'_'.join(map(str,LABELS[a])),*perm[e,a,i,m]]
                          for e,a in product(range(20),repeat=2)])
    res=pd.DataFrame(outputs,columns=['class','measure','effect','min_n','max_n','estimate','min_fold','max_fold',
        'chrom_boot_025','chrom_boot_975','permutations','n_ge','n_le','n_abs_ge'])
    tsv(res,'crossfit_trajectory.tsv')
    tsv(pd.DataFrame(perms,columns=['class','measure','early_control_indices','adult_control_indices','early_shift',
                                  'adult_shift','interaction']),'crossfit_permutations.tsv.gz')
    print(res[res.measure.eq('PC1')].round(4).to_string(index=False))
    print(res[res.measure.ne('PC1')&res['class'].isin(['AB_both','AB_difference'])].round(4).to_string(index=False))
    # Label-blind bins avoid preferential selection in one genotype, at the cost
    # of asking a complementary question about the pooled population.
    sel=selection(pc.mean(axis=2).T,chrom,marked,shared,never)
    blind=[]
    for i,label in enumerate(CLASSES):
        take=sel[label]
        val=pc[:,take,:].mean(axis=1)
        if label=='AB_difference': val-=pc[:,sel['AB_comparator'],:].mean(axis=1)
        blind.append([label,len(take),*val.ravel(),*interaction_ci(val)])
    blind=pd.DataFrame(blind,columns=['class','n',*[f'{age}_{s}' for age in AGES for s in SAMPLES],
              'early_shift','adult_shift','interaction','ci_low','ci_high','welch_df'])
    print('Genotype-blind trajectories, animal-based approximate intervals')
    print(blind.round(4).to_string(index=False))
    tsv(blind,'blind_trajectory.tsv')
if __name__=='__main__': main()
