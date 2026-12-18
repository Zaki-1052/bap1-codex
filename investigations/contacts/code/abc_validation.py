# investigations/contacts/code/abc_validation.py
"""Check the impact of gating and identify possible Hi-C replacements in historical ABC."""
from common import *
from restore_pairs import recover,KEY
from scipy.stats import spearmanr

def main():
    info()
    paths=[]
    d=pd.read_csv(ABC/'results/delta_abc_all_pairs.tsv',sep='\t')
    small=pd.read_csv(ABC/'results/delta_abc_significant.tsv',sep='\t')
    near=d.delta_ABC.abs().gt(.01)
    print('above strict threshold',near.sum(),'source file',len(small))
    paths.append(ABC/'results/delta_abc_significant.tsv')
    # Source may have applied a cutoff before rounding.
    margin=small.merge(d.loc[near,KEY],on=KEY,how='outer',indicator=True,validate='one_to_one')
    discrep=margin.loc[~margin._merge.eq('both'),KEY+['_merge']].merge(d[KEY+['delta_ABC']],on=KEY)
    print('source discrepancies at printed threshold',len(discrep))
    assert discrep.delta_ABC.abs().eq(.01).all()
    r=pd.read_csv(OUT/'abc_restored_pairs.tsv.gz',sep='\t')
    x=recover(d,r)
    assert len(x)==len(d)==179709
    assert len(r)==x.restored_genotype.ne('neither').sum()
    assert np.isclose(x.loc[x.restored_genotype.eq('neither'),'delta_ABC'],d.loc[x.restored_genotype.eq('neither'),'delta_ABC'],atol=1.01e-6).all()
    z=x.merge(r[KEY+['dABC_fixed','dAC_fixed','lost_threshold']],on=KEY,validate='one_to_one')
    np.testing.assert_allclose(z.delta_ABC,z.dABC_fixed,atol=1e-9)
    np.testing.assert_allclose(z.delta_unnorm,z.dAC_fixed,atol=1e-9)
    print('cutoff impact of floating point at 0.01',z[z.delta_ABC.abs().le(.01)!=z.lost_threshold])
    # Check any positive contacts plausibly filled by qc_hic. The exact self-contact
    # diagnostic is highly specific because the pipeline uses a fixed value at <=5kb.
    # Rounded values can coincide by chance so report upper-bound candidate counts.
    for g in ['WT','KO']:
        file=ABC/'repo/results'/f'{g}_cerebellum'/'Predictions/EnhancerPredictionsFull_threshold0.02_self_promoter.tsv'
        paths.append(file)
        pred=pd.read_csv(file,sep='\t')
        slf=pred[pred.isSelfPromoter]
        same=slf.assign(equal=slf.hic_contact.eq(slf.powerlaw_contact)).groupby('TargetGene').equal.all()
        guesses=x.loc[x.TargetGene.isin(same.index[same])]
        law=np.exp(5.9594510043736655-1.024238616787792*np.log(guesses.distance.clip(lower=5000)+1))
        verified=guesses.assign(matches=(guesses['hic_contact_'+g]-law).abs().le(.50001e-6)).groupby('TargetGene').matches.all()
        x['candidate_imputed_'+g]=x.TargetGene.isin(verified.index[verified])
        print(g,'matches all self promoters',same.sum(),'and all saved contacts',verified.sum(),
              'pairs',x['candidate_imputed_'+g].sum())
    g=pd.read_parquet(CACHE/'genes.parquet')
    x['has_RNA']=x.TargetGene.isin(g.loc[g.adult_lfc.notna(),'name'])
    x['source_delta']=d.delta_ABC
    x['source_class']=np.select([d.delta_ABC>.01,d.delta_ABC<-.01],['gain','loss'],default='other')
    x['restored_class']=np.select([x.delta_ABC>.01,x.delta_ABC<-.01],['gain','loss'],default='other')
    x['candidate_imputed']=x.candidate_imputed_WT|x.candidate_imputed_KO
    rows=[]
    for pop,w in [('all',x),('RNA',x[x.has_RNA]),('RNA_nonpromoter',x[x.has_RNA&x['class'].ne('promoter')])]:
        for gate,s in [('all',w),('restored_only',w[w.restored_genotype.ne('neither')])]:
            for source in ['gain','loss','other']:
                b=s[s.source_class.eq(source)]
                rows.append({'population':pop,'gate':gate,'source_class':source,'n':len(b),
                             **{t:int(b.restored_class.eq(t).sum()) for t in ['gain','loss','other']}})
    summary=pd.DataFrame(rows)
    print(summary.to_string(index=False))
    tsv(summary,'abc_threshold_transition.tsv')
    tsv(x.loc[x.candidate_imputed,KEY+['has_RNA','candidate_imputed_WT','candidate_imputed_KO']],
        'abc_possible_imputations.tsv.gz')
    tsv(discrep,'abc_threshold_rounding.tsv')
    file_index(paths,'abc_validation_files.tsv')

if __name__=='__main__': main()
