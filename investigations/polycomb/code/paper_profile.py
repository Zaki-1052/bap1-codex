# investigations/polycomb/code/paper_profile.py
"""Show the same candidate set for all locus-level examples and separate these from whole genes."""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from gene_sets_masks import LOCI
from me1_within import K36_ALL
from measure import fetch


def run(stage):
    labels=['me1','adult','early','ac']+(['ub','normal'] if stage=='all' else [])
    whole=read(TAB/'me1_gene_initial_features.tsv.gz')
    genes=whole[whole.name.isin(LOCI)].set_index('name',verify_integrity=True).loc[LOCI].reset_index()
    d=genes[['id','id10','chrom','name','gene_bp','retained_bp','strand','expressed','early_lfc','adult_lfc',
             'interaction_lfc','early_q','adult_q','interaction_q','k36_effect','k36_effect_drop4']].copy()
    for name in labels:
        x=read(TAB/f'coding_{name}_examples.tsv').set_index('id',verify_integrity=True).loc[genes.id].reset_index()
        assert x.name.equals(genes.name) and x.model.eq('coding_map30_depth_main').all()
        d[name]=x.logFC
        d[name+'_fdr']=x.q
    predictions=read(TAB/'me1_prediction_initial_predictions.tsv.gz')
    p=predictions[(predictions.version=='fit')&(predictions.scope=='long')&(predictions.outcome=='adult')]
    d['me1_only_prediction']=p.set_index('id').reindex(d.id).me1.to_numpy()
    d['all_mark_prediction_initial']=p.set_index('id').reindex(d.id).complete.to_numpy()
    c=read(TAB/'paper_site_candidates.tsv')
    assert c.landmark.is_unique
    ini=read(TAB/'paper_sites_adult.tsv')
    assert c.landmark.equals(ini.landmark) and c.candidate.equals(ini.candidate)
    u=ini[ini.candidate].reset_index(drop=True)
    for key in ['gain','loss','below','above','uncertain','untested']:
        assert u[key].notna().all()
        u[key]=u[key].astype(bool)
    assert u[['below','above','uncertain','untested']].sum(axis=1).eq(1).all()
    for name in labels:
        z=read(TAB/f'paper_sites_{name}.tsv').set_index('landmark').loc[u.landmark].reset_index()
        assert u.locus.equals(z.locus)
        for term in ['mean_first','mean_second','log_change']:
            u[name+'_'+term]=z[term]
    # The core table's measured row index is shared by full and subset exports.
    reference=read(TAB/'joint_sites_all.tsv.gz').set_index('landmark')
    region=fetch('ub','local',columns=['row',*K36_ALL])
    from anchors import read_panel
    pop=read_panel(use='all').set_index('landmark',verify_integrity=True).loc[u.landmark]
    np.testing.assert_array_equal(pop.center,u.center)
    k=region.set_index('row').loc[pop.row,K36_ALL]
    y=np.log2(1.+k.to_numpy()).reshape(len(k),2,6)
    delta=y[:,1]-y[:,0]
    np.testing.assert_allclose(delta[:,[0,1,2,4,5]].mean(axis=1),u.k36me2_d,atol=2.e-6)
    u['k36_all6']=delta.mean(axis=1)
    primary=u.primary
    np.testing.assert_array_equal(u.loc[primary,'relative_new'],reference.loc[u.loc[primary,'landmark'],'relative_new'])
    records=[]
    for label,flag in [('all',np.ones(len(u),bool)),('acetylation_loss',u.ac_loss),('primary',u.primary)]:
        for locus,z in u[flag].groupby('locus'):
            records.append(dict(group=label,locus=locus,n=len(z),peak=z.epi_me3_mut.sum(),new=z.relative_new.sum(),
                      fit=z.logFC.notna().sum(),positive=z.logFC.gt(0).sum(),negative=z.logFC.lt(0).sum(),
                      supported=z.gain.sum(),loss=z.loss.sum(),high=z.above.sum(),low=z.below.sum(),
                      uncertain=z.uncertain.sum(),unfit=z.untested.sum(),
                      positive_k36=z.k36_all6.gt(0).sum(),partner=z.normal_partner_region.sum(),
                      me3_median=z.logFC.median(),me3_max=z.logFC.max(),k36_median=z.k36_all6.median(),
                      **{k+'_median_log':z[k+'_log_change'].median() for k in labels}))
    results=pd.DataFrame(records)
    prefix='paper_profile_'+stage+'_'
    write(d,TAB/(prefix+'genes.tsv'))
    write(u,TAB/(prefix+'candidates.tsv'))
    write(results,TAB/(prefix+'counts.tsv'))
    print(d[['name','adult_lfc','k36_effect',*labels,'me1_only_prediction','all_mark_prediction_initial']].round(3).to_string(index=False))
    print(results[results.group.eq('all')].round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','all'])
    run(p.parse_args().stage)

