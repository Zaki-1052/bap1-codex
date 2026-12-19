# investigations/polycomb/code/methyl_mask.py
"""Recheck the same four methyl-mark groups under paired H3K27me3 reference alignments."""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from mask_quantify import PANEL,MODES
from mask_effects import matrix
from methyl_readouts import ARM,CONTRAST,summarize,interaction,chromosome_draws


def run(scope):
    studies,observed=matrix(scope)
    panel=read(PANEL).set_index('run_accession').loc[studies.run].reset_index()
    assert panel.label.equals(studies.label)
    panel['key']=studies.run.to_numpy()
    unit=read(TAB/'mask_units.tsv.gz')
    center=unit.reset_index()[unit.panel.eq('summit')].set_index('key',verify_integrity=True)
    assert len(center)==5037 and center.bp.eq(4001).all()
    previous=read(TAB/f'within_mask_{scope}_checks.tsv')
    table=[]
    for label in ['main','genes']:
        d=read(TAB/f'methyl_keys_{label}.tsv')
        u=center.loc[d.landmark]
        assert np.array_equal(u.chrom,d.chrom)
        index=u['index'].to_numpy()
        w=d[ARM].to_numpy()
        np.testing.assert_allclose(w.sum(axis=0),1.)
        draw=chromosome_draws(d.chrom.to_numpy())
        denominator=draw(w)
        for scale in ['ratio','meanlog']:
            samples={};rep={}
            for method in ['hard','full']:
                depth=studies[method].to_numpy()
                audit=previous[previous.method.eq(method)].set_index('key').loc[studies.run]
                np.testing.assert_array_equal(audit.depth,depth)
                x=observed[index,MODES.index(method),:]*1.e6/depth[None,:]
                if scale=='meanlog':
                    x=np.log2(x+.25)
                a=w.T@x
                b=np.stack([draw(x*w[:,j,None])/denominator[:,j,None] for j in range(4)],axis=1)
                if scale=='ratio':
                    assert min(a.min(),b.min())>0.
                    a=np.log2(a);b=np.log2(b)
                samples[method]=a
                rep[method]=b
            samples['full_minus_hard']=samples['full']-samples['hard']
            rep['full_minus_hard']=rep['full']-rep['hard']
            for name,coef in CONTRAST.items():
                for method in samples:
                    v=np.asarray(coef)@samples[method]
                    boot=np.einsum('k,rkj->rj',coef,rep[method])
                    assert np.isfinite(boot).all()
                    scores={}
                    setting=dict(regions=label,scale=scale,contrast=name,reference=method)
                    for age,ids in panel.groupby('stage').indices.items():
                        s=panel.iloc[ids].reset_index(drop=True)
                        assert s.condition.tolist()==['ctrl']*4+['mut']*4
                        r=summarize(v[ids],boot[:,ids],s)
                        table.append(dict(**setting,age=age,**r[0]))
                        scores[age]=r
                    if scope=='all':
                        r=interaction(scores['P12'],scores['adult'])
                        table.append(dict(**setting,age='adult_minus_early',**r))
    out=pd.DataFrame(table)
    write(out,TAB/f'methyl_mask_{scope}_estimates.tsv')
    print(out.query("age=='adult' and contrast in ['K_average','M_average','high_both_minus_low_both']")[
        ['regions','scale','contrast','reference','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('scope',choices=['adult','all'])
    run(p.parse_args().scope)

