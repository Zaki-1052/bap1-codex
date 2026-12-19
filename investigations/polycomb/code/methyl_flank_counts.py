# investigations/polycomb/code/methyl_flank_counts.py
"""Attach direct proper-midpoint and nuclear RNA counts in the 4,437 common flanking windows."""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write,hash_file
from methyl_export import OUT
from window_rna import LIBS


def run(stage):
    marks=['early','adult','ac','me1']+(['ub'] if stage=='ub' else [])
    regions=read(TAB/'side_measures.tsv.gz')
    proximal=read(TAB/'mask_windows.tsv.gz')
    profiles=read(OUT/'libraries.tsv')
    act=read(TAB/'window_rna_counts.tsv.gz')
    rna=read(TAB/'window_rna_metadata.tsv').set_index('sample').loc[LIBS].reset_index()
    s=pd.read_parquet(OUT/'flanks.parquet',use_threads=False)
    assert len(regions)==4437 and regions.landmark.is_unique
    samples=[];matrices={}
    for m in marks:
        a=read(TAB/f'side_{m}_depth.tsv')
        info=read(TAB/f'coding_{m}_libraries.tsv')
        assert a.key.equals(info.key) and a.condition.equals(info.condition)
        assert a.map30.equals(info.map30)
        if m!='ub':
            assert info.key.tolist()==profiles.loc[profiles.assay.eq(m),'key'].tolist()
        u=read(TAB/f'side_{m}_counts.tsv.gz')
        assert u.landmark.equals(regions.landmark) and u.chrom.equals(regions.chrom)
        matrices[m]=(a,u)
        samples.append(info[['key','label','condition','rep','age','sex','collection','map30']].assign(
                   assay=m,unit='proper_midpoint',denominator=info.map30,normalization='autosomal_MAPQ30'))
    samples.append(pd.DataFrame(dict(key=LIBS,label=LIBS,condition=['ctrl']*7+['mut']*7,
                    rep=list(range(1,8))*2,age=rna.age_days,sex=rna.sex,assay='nuclear_RNA',
                    unit='overlapping_pair',denominator=rna.effective,normalization='25kb_TMM')))
    sheet=pd.concat(samples,ignore_index=True)
    assert sheet.key.is_unique
    rows=[]
    for region in ['near','outer']:
        for side in ['left','right']:
            part=s[s.in_4437&s.region.eq(region)&s.side.eq(side)].set_index('landmark').loc[regions.landmark].reset_index()
            assert part.complete.all()
            b=act[act.region.eq(region)&act.side.eq(side)].set_index('landmark').loc[part.landmark]
            c=proximal[proximal.region.eq(region)&proximal.panel.eq(side)].set_index('key').loc[part.landmark]
            for key in ['chrom','start','end']:
                np.testing.assert_array_equal(part[key],b[key])
                np.testing.assert_array_equal(part[key],c[key])
            v=part[['landmark','chrom','center','region','side','start','end']].copy()
            sets=[pd.DataFrame(t[[f'map30_{region}_{side}_{key}' for key in a.key]].to_numpy(),columns=a.key)
                  for a,t in matrices.values()]
            sets.append(b[LIBS].reset_index(drop=True))
            z=pd.concat(sets,axis=1)
            assert z.columns.tolist()==sheet.key.tolist()
            assert np.isfinite(z.to_numpy()).all() and np.all(z.to_numpy()>=0)
            assert np.all(np.floor(z.to_numpy())==z.to_numpy())
            rows.append(pd.concat([v,z.astype('i8')],axis=1))
    table=pd.concat(rows,ignore_index=True)
    assert len(table)==4*4437 and not table.duplicated(['landmark','region','side']).any()
    names=[f'flank_counts_{stage}.parquet',f'flank_libraries_{stage}.tsv']
    table.to_parquet(OUT/names[0],compression='zstd',index=False)
    pd.testing.assert_frame_equal(table,pd.read_parquet(OUT/names[0],use_threads=False),check_exact=True)
    write(sheet,OUT/names[1])
    write(pd.DataFrame([dict(name=n,size=(OUT/n).stat().st_size,sha256=hash_file(OUT/n)) for n in names]),
          OUT/f'flank_counts_{stage}_inventory.tsv')
    print('Verified positions',len(table),'libraries',len(sheet),'per group',sheet.groupby('assay').size().to_dict())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','ub'])
    run(p.parse_args().stage)

