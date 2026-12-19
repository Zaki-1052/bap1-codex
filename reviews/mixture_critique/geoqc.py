# reviews/mixture_critique/geoqc.py
"""Test whether adding author-supplied mCG and hmCG reproduces BS levels."""
import numpy as np
import pyBigWig as bw

from measurements import RAW,PRIOR,OUT,SEVEN,arms,laboratory,read,save,check,ids,per_window,rates
from map_tracks import MAPPED,KEEP,AGES
from laas import memberships


def extract(handle,c,pos):
    n=handle.chroms(c)
    assert pos.min()>=1 and pos.max()+3<n
    grid=np.arange(0,n,10_000_000)
    result=np.full((len(pos),4),np.nan)
    for start in grid:
        stop=min(start+10_000_000,n)
        subset=(pos>=start)&(pos<stop)
        if not subset.any():continue
        left=max(0,int(start-1))
        right=min(n,int(stop+2))
        track=handle.values(c,left,right,numpy=True)
        loc=pos[subset]-left
        result[subset]=np.column_stack([track[loc+j] for j in [-1,0,1,2]])
    return result


def deposited():
    metadata=read(OUT/'laas_tracks.tsv')
    assert metadata['sample'].tolist()==[f'GSM{9705183+i}' for i in range(4)]
    print('pyBigWig',bw.__version__)
    blocks=[]
    for item in metadata.itertuples():
        path=KEEP/item.track
        check(path,item.sha256)
        with bw.open(str(path)) as db:
            print(item.sample,db.header())
            values=[]
            for rec in read(PRIOR/'common.tsv').itertuples():
                c=rec.chrom
                path=RAW/'selected'/(c+'.npz')
                check(path,rec.sha256)
                with np.load(path) as z: pos=z['pos']
                values.append(extract(db,c,pos))
            y=np.concatenate(values)
            print(item.sample,'coverage relative to plus C at -1,0,+1,+2',
                  np.isfinite(y).sum(0), 'extremes',np.nanmin(y),np.nanmax(y))
            assert np.nanmin(y)>=-100 and np.nanmax(y)<=100
            blocks.append(y)
    return np.stack(blocks,axis=1).reshape(-1,2,2,4)


def test(y):
    index=[];bs=[];lab=[];offset=0
    meta=read(OUT/'mapped_files.tsv').set_index('chrom')
    for rec in read(PRIOR/'common.tsv').itertuples():
        c=rec.chrom
        p=MAPPED/f'{c}.npz'
        check(p,meta.at[c,'sha256'])
        with np.load(p) as m,np.load(RAW/'selected'/p.name) as s:
            ix=s['grid']
            np.testing.assert_array_equal(m['pos10'][ix],s['pos'])
            bs.append(m['counts'][ix])
            lab.append(s['lab'][:,:,0].astype(float))
            _,loc=np.unique(s['region'],return_inverse=True)
            index.append(offset+loc)
            offset+=len(np.unique(loc))
    lab=np.concatenate(lab)
    index=np.concatenate(index)
    counts=np.concatenate(bs)
    raw=rates(counts)
    good=counts[:,:,1].min(1)>=5
    assert len(index)==len(y)==len(raw)
    h=y[:,:,0,1:3]
    m=y[:,:,1,1:3]
    totals=h+m
    full=good&np.isfinite(totals).all(axis=(1,2))
    qc=[]
    for j,age in enumerate(AGES):
        measured=np.isfinite(h[:,j])
        paired=np.isfinite(totals[:,j])
        cond=good&np.isfinite(totals[:,j]).all(1)
        old=totals[cond,j].mean(1)
        new=raw[cond,j]
        qc.append(dict(age=age,dyads=len(index),measured_h=measured.sum(),measured_m=np.isfinite(m[:,j]).sum(),
                paired_strand=paired.sum(),negatives=(h[:,j]<0).sum(),zeros=(h[:,j]==0).sum(),
                h_without_m=(measured&~paired).sum(),above_100=(totals[:,j]>100+1e-5).sum(),
                both_strands_BS5=cond.sum(),shared_both_ages=full.sum(),added=old.mean(),
                BS=new.mean(),mean_difference=(old-new).mean(),median_abs_difference=np.median(np.abs(old-new)),
                correlation=np.corrcoef(old,new)[0,1]))
    print(save(qc,'geo_checked.tsv').to_string(index=False))
    q=arms()
    assert len(q)==offset
    selection=memberships(q)
    lib=laboratory()
    n,v=per_window(index,np.column_stack([raw,totals.mean(axis=2),lab]),full)
    records=[]
    for (s,a,t),windows in selection.items():
        keep=windows[n[windows]>0]
        mean=v[keep].mean(0)
        ctr,mut=[mean[4+ids(lib,'adult',3-int(s[1]),gt)].mean() for gt in ['control','mutant']]
        records.append(dict(screen=s,arm=a,pct=t,windows=len(keep),dyads=n[keep].sum(),BS_P7=mean[0],BS_P21=mean[1],
                       sum_P7=mean[2],sum_P21=mean[3],control=ctr,mutant=mut))
    table=save(records,'geo_panels.tsv')
    print(table.groupby(['arm','pct']).mean(numeric_only=True).round(3).to_string())


if __name__=='__main__':test(deposited())
