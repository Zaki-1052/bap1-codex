# investigations/polycomb/code/conway_ev_mask.py
"""Apply the planned telomeric-repeat exclusion to actual 50 kb EV weights.

The reduced EV-only model cannot use the independent clone ChIP profiles.
Retain the reported weights, remove terminal or repeat-containing intervals,
and renormalize each arm. No raw mates or alignments are changed.
"""
import numpy as np
import pandas as pd

from conway_matrix import Panel, PROFILE
from conway_contrasts import choose
from conway_specificity import measured,save_effects
from conway_trim import regions
from helpers import AUTO,TAB,read,write


def main():
    assert PROFILE=='full'
    panel=Panel('ev',50)
    valid=regions(panel).retained.to_numpy()
    weights=read(TAB/'conway_ev_50_all_all_weights.tsv.gz')
    previous=read(TAB/'conway_ev_50_all_effects.tsv.gz')
    masks=choose(panel)
    labels=pd.Index(AUTO).get_indexer(panel.d.chrom)
    assert set(labels)==set(range(19))
    out=[]
    sizes=[]
    for area in ['active_upper','active_all','intergenic_upper']:
        for model in ['local','no_ub'] if area=='active_all' else ['local']:
            selected=weights[(weights.selection==area)&(weights.model==model)]
            assert set(selected.split)=={1,2}
            w=np.zeros((len(panel.d),2))
            mask=masks[area].to_numpy()
            for _,part in selected.groupby('split'):
                assert part.row.is_unique and mask[part.row].all()
                current=part[['high','low']].to_numpy()
                np.testing.assert_allclose(current.sum(axis=0),1.)
                w[part.row]+=.5*current
            tag=dict(selection=area,model=model)
            ref=previous[(previous.selection==area)&(previous.model==model)&
                         (previous['summary']!='rx_difference')]
            assert len(ref)>0
            prior,_=measured(panel,w,labels)
            assert len(ref)==len(prior)
            for q in ref.itertuples(index=False):
                np.testing.assert_allclose(q.estimate,prior[q.summary,q.mark,q.contrast][0],atol=1.e-8)
            chosen=w*valid[:,None]
            mass=chosen.sum(axis=0)
            assert np.min(mass)>.15
            chosen/=mass
            eff=1./(chosen**2).sum(axis=0)
            assert eff.min()>20 and max(np.bincount(labels,weights=x).max() for x in chosen.T)<.8
            scores,_=measured(panel,chosen,labels)
            out.extend(save_effects(prior,dict(**tag,area='all')))
            out.extend(save_effects(scores,dict(**tag,area='repeat_free')))
            out.extend(save_effects(scores,dict(**tag,area='repeat_free'),'all',prior))
            sizes.append(dict(**tag,eligible=mask.sum(),retained=(mask&valid).sum(),
                  retained_fraction_high=mass[0],retained_fraction_low=mass[1],
                  effective_high=eff[0],effective_low=eff[1]))
    t=pd.DataFrame(out)
    write(t,TAB/'conway_ev_mask_effects.tsv')
    write(pd.DataFrame(sizes),TAB/'conway_ev_mask_support.tsv')
    print(t[(t.assay=='tri')&(t['summary']=='ratio')&(t.outcome=='EV')].round(4).to_string(index=False))


if __name__=='__main__':
    main()

