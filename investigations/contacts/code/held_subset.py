# investigations/contacts/code/held_subset.py
"""Evaluate the adult retention subgroup in fully held-out Hi-C libraries."""
from common import *
from itertools import product

def main():
    info()
    d=pd.read_parquet(CACHE/'pc1_bins.parquet').query('clean and both').reset_index(drop=True)
    data=np.stack([d[[f'{a}_{s}' for s in SAMPLES]].to_numpy() for a in AGES],axis=1).reshape(len(d),4,3)
    rows=[];bychrom=[];ordinal=[]
    c=d.chrom.str[3:].astype(int).to_numpy()-1
    # Each of four groups contributes two libraries to selection, one to evaluation.
    # The selector itself only uses three groups. Hold out each early mutant in turn too.
    for held in product(range(3),repeat=4):
        aval=data[:,np.arange(4),list(held)]
        select=(data.sum(axis=2)-aval)/2
        # Avoid changing equality at rounded PC1 zero after summation/subtraction.
        sc,sm,ac,am=np.round(select.T,6)
        flip=(sc>0)&(ac<0)
        delta=np.round(am-ac,6)
        ageeffect=aval[:,1]-aval[:,0]
        adulteffect=aval[:,3]-aval[:,2]
        did=adulteffect-ageeffect
        for label,m in [('all',flip),('higher',flip&(delta>.2)),('rest',flip&(delta<=.2)),
                        ('in_A',flip&(am>0)),('in_B',flip&(am<0)),('lower',flip&(delta<0)),
                        ('in_A_and_higher',flip&(am>0)&(delta>.2)),('high_confidence_flip',flip&(sc>.2)&(ac<-.2)),
                        ('high_confidence_higher',flip&(sc>.2)&(ac<-.2)&(delta>.2)),
                        ('high_confidence_in_A',flip&(sc>.2)&(ac<-.2)&(am>0)),
                        ('higher_shared_bp',flip&(delta>.2)&(d.me3_shared_bp.to_numpy()>=500))]:
            assert m.sum()>0
            rows.append([label,*np.add(held,1),m.sum(),*select[m].mean(axis=0),*aval[m].mean(axis=0),
                        ageeffect[m].mean(),adulteffect[m].mean(),did[m].mean(),
                        (aval[m,3]>0).mean(),(aval[m,2]>0).mean(),(aval[m,3]>aval[m,2]+.2).mean()])
            nc=np.bincount(c[m],minlength=19)
            values=np.bincount(c[m],weights=did[m],minlength=19)
            bychrom.append([label,nc,values])
        ordinal.append([*np.add(held,1),np.corrcoef(delta[flip],adulteffect[flip])[0,1],
                        np.corrcoef(delta[flip],ageeffect[flip])[0,1],
                        np.corrcoef(delta[flip],did[flip])[0,1]])
    folds=['young_ctrl','young_mut','adult_ctrl','adult_mut']
    tab=pd.DataFrame(rows,columns=['subset',*folds,'n',*['select_'+s for s in folds],
                         *['held_'+s for s in folds],'early_shift','adult_shift','interaction',
                         'fraction_adult_mut_A','fraction_adult_ctrl_A','fraction_adult_delta_gt_02'])
    tsv(tab,'held_folds.tsv')
    tsv(pd.DataFrame(ordinal,columns=folds+['r_adult','r_early','r_interaction']),'held_continuous.tsv')
    rng=np.random.default_rng(721)
    w=rng.multinomial(19,np.ones(19)/19,size=3000)
    summary=[]
    for label,a in tab.groupby('subset'):
        nx=np.stack([nc for name,nc,v in bychrom if name==label])
        sx=np.stack([v for name,nc,v in bychrom if name==label])
        boot=((w@sx.T)/(w@nx.T)).mean(axis=1)
        summary.append([label,a.n.min(),a.n.max(),a.early_shift.mean(),a.adult_shift.mean(),
             a.interaction.mean(),a.interaction.min(),a.interaction.max(),*np.quantile(boot,[.025,.975]),
             a.fraction_adult_mut_A.mean(),a.fraction_adult_ctrl_A.mean(),a.fraction_adult_delta_gt_02.mean()])
    out=pd.DataFrame(summary,columns=['subset','n_min','n_max','early_shift','adult_shift','interaction',
        'min_fold_interaction','max_fold_interaction','chrom_boot025','chrom_boot975',
        'adult_mut_A','adult_ctrl_A','adult_delta_gt_02'])
    print(out.round(4).to_string(index=False))
    tsv(out,'held_summary.tsv')
if __name__=='__main__': main()
