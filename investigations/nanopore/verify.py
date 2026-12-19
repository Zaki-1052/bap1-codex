# investigations/nanopore/verify.py
"""Independent reference comparisons and numerical invariants for the reported results."""
from pathlib import Path
import argparse
from data import np,pd,TAB,DL,SEQ,R,read,write,hash_file,MOUSE_NAMES,profiles
from design import LAB,TECH,MICE


def references():
    # Verify all referenced static inputs. No query is made during this check.
    hashes=[]
    for table in ['downloads','archive_sources','source_files','ace_sources']:
        for row in read(TAB/f'{table}.tsv').itertuples():
            path=DL/row.name
            assert path.stat().st_size==row.bytes and hash_file(path)==row.sha256,path
            hashes.append(row.name)
    assert len(set(hashes))==len(hashes)
    print('published downloads passed byte length and SHA-256',len(hashes),flush=True)
    atlas=read(TAB/'public_totals.tsv')
    raw=atlas[atlas.minimum.eq(1)]
    assert raw.calls.sum()==1714672339 and raw.H.sum()==169232787
    assert raw.masked_all_depths.eq(0).all()
    assert (raw.calls==raw.reported_calls).all() and (raw['median']==raw.reported_median).all()
    assert np.max(np.abs(raw.pct_H-raw.reported_H))<.06
    assert np.max(np.abs(raw.pct_M-raw.reported_M))<.05
    assert (atlas.H+atlas.M+atlas.C==atlas.calls).all()
    print('archive totals match paper; max absolute discrepancy of displayed percentages',
          max(np.max(abs(raw.pct_H-raw.reported_H)),np.max(abs(raw.pct_M-raw.reported_M))))
    mapping=read(TAB/'mapping.tsv')
    assert mapping.exact.sum()==18695200 and mapping.visible.sum()==12007819
    assert mapping.reverse.sum()==77362
    rt=read(TAB/'rtracklayer.tsv')
    assert rt.Freq.sum()==117869 and rt.loc[rt.direction.eq(-1),'Freq'].sum()==mapping.reverse.sum()


def parent_reference():
    """The independent study and key memberships are shared. Only aggregation differs here."""
    parent=read(SEQ/'lab_effects.tsv.gz')
    current=read(TAB/'laboratory_slopes.tsv.gz')
    x=current[current.version.eq('lab_full')&current['sample'].isin(LAB)&
              current.outcome.isin(['T','H','M','untyped','valid'])&current.model.isin(
                  ['level','marginal','common','joint','formation','titration'])].copy()
    x['effect']=x['sample'].map(dict(zip(LAB,['P12_ctrl','P12_mut','adult_ctrl','adult_mut'])))
    x['feature']=x.predictor
    x['outcome']=x.outcome.replace({'T':'total','valid':'depth'})
    y=parent[parent.version.eq('primary')&parent['source'].eq('lab')]
    keys=['effect','outcome','feature','group','model']
    matched=x.merge(y,on=keys,validate='1:1',how='left',suffixes=['_here','_reference'])
    assert len(matched)==len(x) and not matched.value_reference.isna().any()
    for field in ['value','lo','hi','tiles_min','tiles_max','dyads_min','dyads_max']:
        np.testing.assert_allclose(matched[field+'_here'],matched[field+'_reference'],rtol=1e-8,atol=1e-7)
    matched['absolute_gap']=abs(matched.value_here-matched.value_reference)
    counts=matched.groupby(['group','outcome'],as_index=False).absolute_gap.agg(['size','max'])
    write(counts,TAB/'reference_check.tsv')
    print('existing lab reference',len(matched),'cells, maximum gap',matched.absolute_gap.max(),
          hash_file(SEQ/'lab_effects.tsv.gz'),flush=True)


def slope_check(stage):
    d=read(TAB/f'{stage}_slopes.tsv.gz')
    assert np.isfinite(d[['value','lo','hi','split_lo','split_hi']].to_numpy()).all()
    assert np.all(d.lo<=d.value+1.e-9) and np.all(d.value<=d.hi+1.e-9)
    assert np.all(d.split_lo<=d.value+1.e-9) and np.all(d.value<=d.split_hi+1.e-9)
    keys=['group','version','kind','sample','model','predictor']
    z=d[d['sample'].isin(MICE+LAB+TECH+['mice'])].pivot(index=keys,columns='outcome',values='value')
    assert z[['H','T','M','amount','composition']].notna().all().all()
    np.testing.assert_allclose(z.H,z.amount+z.composition,atol=1.e-7)
    np.testing.assert_allclose(z['T'],z.H+z.M+(z.untyped.fillna(0) if 'untyped' in z else 0),atol=1.e-7)
    if stage!='laboratory':
        ind=['group','version','kind','model','predictor','outcome']
        fixed=d[d['sample'].isin([*MICE,'mice'])].pivot(index=ind,columns='sample',values='value')
        np.testing.assert_allclose(fixed.mice,(fixed.CBM2+fixed.CBM3)/2,atol=1.e-7)
        print(stage,len(d),'tested reported slopes, components and per-mouse means')
    else: print(stage,len(d),'tested reported slopes and components')


def match_checks():
    d=read(TAB/'balance_direct.tsv')
    bound=read(TAB/'balance_bounds.tsv')
    x=read(TAB/'orientation_balance.tsv.gz')
    k=x[x.panel.eq('reserved')&x['sample'].eq('mice')&x.arm.eq('gain_minus_loss')].set_index(['method','metric'])
    for (method,tag),part in bound.groupby(['method','subset']):
        assert len(part)==8
        assert (part.fails_free_min<=part.fails_common_min).all()
        assert (part.fails_free_max>=part.fails_common_max).all()
        if method!='strict':
            for metric,field in [('min_gap','fails_free_min'),('max_gap','fails_free_max'),('T','gap')]:
                np.testing.assert_allclose(part[field].mean(),k.at[(method,tag+'_'+metric),'value'],atol=1.e-7)
    assert (d.T_gt_n+d.T_lt_n+d.T_eq_n==d.n).all()
    np.testing.assert_allclose(d.T_gap,d.M_gap+d.H_gap,atol=1.e-7)
    print('independent chromosomal means, missingness bounds and directional counts agree')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['base','all'])
    mode=p.parse_args().mode
    parent_reference()
    for stage in ['core','laboratory']+(['support','specificity'] if mode=='all' else []):slope_check(stage)
    match_checks()
    if mode=='all':references()


if __name__=='__main__':main()
