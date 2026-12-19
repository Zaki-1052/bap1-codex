# investigations/polycomb/code/takei_granule_profiles.py
"""Summarize the two published mRNA clusters called granule separately in each image replicate."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from helpers import TAB,read,write,hash_file
from takei_association import MAIN
from takei_reference import STUDY,CROSSWALK
from takei_rebuild import record
from takei_spots import IDS,MEASUREMENTS,SPOTS

TRACKS=MAIN+MEASUREMENTS


def path(rep):
    return STUDY/f'granule_rep{rep}.parquet'


def field(r,meta,n_bins):
    source=SPOTS/r.file
    assert hash_file(source)==r.sha
    p=pd.read_parquet(source,columns=[*IDS,'leiden','bin_number',*TRACKS],use_threads=False)
    assert len(p)==r.rows and p.rep.eq(r.rep).all() and p.fov.eq(r.fov).all()
    d=p.loc[p.leiden.isin([0,1])].reset_index(drop=True)
    assert d[TRACKS].notna().all().all()
    assert set(d.cellID)==set(meta.cellID) and meta.cellID.is_unique
    known=meta.set_index('cellID')
    assert d.cellID.map(known.leiden).equals(d.leiden.astype(known.leiden.dtype))
    total=d.groupby('cellID').size()
    d=d[d.bin_number.ge(0)].reset_index(drop=True)
    labels=d.bin_number.to_numpy(dtype='i8')+n_bins*d.leiden.to_numpy(dtype='i8')
    assert labels.min()>=0 and labels.max()<n_bins*2
    individual=d.cellID.to_numpy(dtype='i8')
    cell_bin=individual*(2*n_bins)+labels
    keys,inv,nt=np.unique(cell_bin,return_inverse=True,return_counts=True)
    cell_weight=1./nt[inv]
    cell_count=np.bincount(keys%(2*n_bins),minlength=2*n_bins)
    np.testing.assert_allclose(np.bincount(labels,weights=cell_weight,minlength=2*n_bins),cell_count,atol=1.e-7)
    summary=known[['rep','fov','leiden','nuc_volume(um3)','n_positive','total_signal']].copy()
    summary['spots']=total
    summary['usable']=d.groupby('cellID').size()
    summary['bins']=d.groupby('cellID').bin_number.nunique()
    assert summary.notna().all().all() and (summary.bins<=summary.usable).all()
    for mark in MAIN:
        summary['median__'+mark]=d.groupby('cellID')[mark].median()
    print('field',r.rep,r.fov,'cells and DNA spots',len(summary),len(d),flush=True)
    return dict(labels=labels.astype('i4'),cell_weight=cell_weight,cell_count=cell_count,
                tracks={mark:d[mark].to_numpy(copy=True) for mark in TRACKS}),summary.reset_index()


def means(sums,den):
    return np.divide(sums,den,out=np.full(len(sums),np.nan),where=den>0)


def run(rep):
    files=read(TAB/f'takei_spots_rep{rep}.tsv')
    assert files.fov.is_unique and files.rep.eq(rep).all()
    cells=read(TAB/'takei_granule_mrna.tsv.gz')
    q=cells[cells.rep.eq(rep)].copy()
    assert len(q)==[1075,1261][rep-1] and not q.duplicated(IDS).any()
    assert set(files.fov)==set(q.fov)
    bins=pd.read_parquet(CROSSWALK,use_threads=False)
    N=2*len(bins)
    frames=[];per_cell=[]
    for r in files.itertuples(index=False):
        x,summary=field(r,q[q.fov.eq(r.fov)],len(bins))
        frames.append(x)
        per_cell.append(summary)
    m=pd.concat(per_cell,ignore_index=True)
    assert len(m)==len(q) and not m.duplicated(IDS).any()
    write(m,TAB/f'takei_granule_rep{rep}_cells.tsv.gz')
    print(m.groupby(['fov','leiden'])[['spots','bins','nuc_volume(um3)','n_positive']].median().round(3).to_string())
    spatial=np.concatenate([f['labels'] for f in frames])
    weights=np.concatenate([f['cell_weight'] for f in frames])
    n=np.bincount(spatial,minlength=N)
    ncell=np.sum([f['cell_count'] for f in frames],axis=0)
    catalog=pd.concat([bins[['bin_id','chrom','start','end','complete','autosome']].assign(rep=rep,leiden=i)
                       for i in [0,1]],ignore_index=True)
    reference=record(rep)
    assert json.loads(reference.with_suffix('.json').read_text())['sha']==hash_file(reference)
    stored=pd.read_parquet(reference,use_threads=False).query("cell_type=='Granule'").set_index('bin_id').loc[bins.bin_id]
    np.testing.assert_array_equal(n.reshape(2,-1).sum(axis=0),stored.spots)
    np.testing.assert_array_equal(ncell.reshape(2,-1).sum(axis=0),stored.cells)
    obs={'spots':n,'cells':ncell}
    for mark in TRACKS:
        a=np.concatenate([f['tracks'].pop(mark) for f in frames])
        assert np.isfinite(a).all() and len(a)==len(spatial)
        obs[mark]=pd.Series(a).groupby(spatial).median().reindex(np.arange(N)).to_numpy()
        obs['mean__'+mark]=means(np.bincount(spatial,weights=a,minlength=N),n)
        obs['equal_mean__'+mark]=means(np.bincount(spatial,weights=weights*a,minlength=N),ncell)
        if mark in MAIN:
            k=(a>1.5)
            hits=np.bincount(spatial[k],minlength=N)
            obs['above__'+mark]=means(hits,n)
            obs['equal_cell__'+mark]=means(np.bincount(spatial[k],weights=weights[k],minlength=N),ncell)
            restored=means(hits.reshape(2,-1).sum(axis=0),stored.spots.to_numpy())
            np.testing.assert_allclose(restored,stored['above__'+mark],atol=1.e-10,equal_nan=True)
        if mark=='n_per_dist(um)':
            for dist in [.1,.2,.3,.4,.5]:
                below=np.bincount(spatial[a<dist],minlength=N)
                equal=np.bincount(spatial[a==dist],minlength=N)
                obs[f'under_{dist}']=below
                obs[f'equal_{dist}']=equal
                np.testing.assert_array_equal(below.reshape(2,-1).sum(axis=0),stored[f'under_{dist}'])
                np.testing.assert_array_equal(equal.reshape(2,-1).sum(axis=0),stored[f'equal_{dist}'])
        print('checked',mark,int(np.sum(n>0)),flush=True)
    combined=pd.concat([catalog,pd.DataFrame(obs)],axis=1)
    assert len(combined)==N
    target=path(rep)
    combined.to_parquet(target,index=False,compression='zstd')
    index=dict(path=target,rep=rep,n=N,fields=len(files),n_cells=len(m),n_spots=int(n.sum()),sha=hash_file(target),
               source=hash_file(TAB/f'takei_spots_rep{rep}.tsv'),labels=hash_file(TAB/'takei_granule_mrna.tsv.gz'),
               script=hash_file(Path(__file__)))
    write(pd.DataFrame([index]),TAB/f'takei_granule_rep{rep}_summary.tsv')
    print('saved',index,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('rep',type=int,choices=[1,2])
    run(p.parse_args().rep)
