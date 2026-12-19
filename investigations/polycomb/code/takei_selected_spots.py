# investigations/polycomb/code/takei_selected_spots.py
"""Determine whether excluding unclustered spots reproduces the archived fraction and edge summaries."""
import numpy as np
import pandas as pd

from helpers import TAB,read,write,hash_file
from takei_reference import STUDY,MEDIAN,FRACTION
from takei_rebuild import TYPES,CHANNELS,SPECIAL,metadata,reference,means
from takei_spots import CELLS,MARKS

TARGETS=['H3K27me2','H3K27me3']
SECTIONS=[.1,.2,.3,.4,.5]


def profile(rep):
    return STUDY/f'assigned_{rep}.parquet'


def stage(r,fov,path,n):
    x=pd.read_parquet(path,columns=['leiden','bin_number','cellID','dbscan_ldp_nbr_allele',*CHANNELS],use_threads=False)
    eligible=x.leiden.isin(CELLS)&x.bin_number.ge(0)
    allele=x.dbscan_ldp_nbr_allele
    assert allele[eligible].notna().all() and (allele[eligible].eq(-1)|allele[eligible].gt(0)).all()
    d=x[eligible&allele.gt(0)].reset_index(drop=True)
    assert d[CHANNELS].notna().all().all()
    # Each cell ID is unique only within this (replicate, field of view).
    kind=d.leiden.map(CELLS).map({k:i for i,k in enumerate(TYPES)})
    idx=(kind*(n//len(TYPES))+d.bin_number).to_numpy(dtype='i4')
    key=idx+d.cellID.to_numpy(dtype='i8')*n
    a,inv,freq=np.unique(key,return_inverse=True,return_counts=True)
    weight=1./freq[inv]
    counts=np.bincount(idx,minlength=n)
    ncell=np.bincount(a%n,minlength=n)
    np.testing.assert_allclose(ncell,np.bincount(idx,weights=weight,minlength=n),atol=1.e-6)
    out={'spots':counts,'cells':ncell}
    def tally(flag):
        return np.bincount(idx[flag],minlength=n)
    def weighted(flag):
        return np.bincount(idx[flag],weights=weight[flag],minlength=n)
    for marker in CHANNELS:
        z=d[marker].to_numpy()
        out['above__'+marker]=tally(z>1.5)
        out['ties__'+marker]=tally(z==1.5)
        if marker in SPECIAL:
            out['equal_cell__'+marker]=weighted(z>1.5)
            out['inclusive_cell__'+marker]=weighted(z>=1.5)
    for distance in SECTIONS:
        z=d['n_per_dist(um)'].to_numpy()
        out[f'under_{distance}']=tally(z<distance)
        out[f'equal_{distance}']=tally(z==distance)
    first,second=[d[k].to_numpy() for k in TARGETS]
    for name,rule in [('strict',np.greater),('inclusive',np.greater_equal)]:
        a=rule(first,1.5);b=rule(second,1.5)
        for label,y in [('di_only',a&~b),('both',a&b),('other_only',~a&b),('neither',~a&~b)]:
            out[name+'_tri_'+label]=tally(y)
            out[name+'_cell_tri_'+label]=weighted(y)
    print(r,fov,'all',int(eligible.sum()),'assigned',len(d),flush=True)
    return pd.DataFrame(out)


def verify(frame,v):
    old=reference(MEDIAN,frame)
    f=reference(FRACTION,frame)
    np.testing.assert_array_equal(v.spots,old.edge_total)
    report=[];edges=[]
    for cell in TYPES:
        select=frame.cell_type.eq(cell).to_numpy()
        for marker in CHANNELS:
            n=v.loc[select,'spots'].to_numpy()
            expected=f.loc[select,marker].to_numpy()*n
            np.testing.assert_allclose(expected,np.rint(expected),rtol=0.,atol=1.e-7)
            reported=np.rint(expected).astype(int)
            pred=v.loc[select,'above__'+marker].to_numpy()
            tie=v.loc[select,'ties__'+marker].to_numpy()
            a=pred-reported
            b=a+tie
            report.append(dict(cell=cell,marker=marker,n=int(select.sum()),spots=n.sum(),ties=tie.sum(),
                         strict=(a==0).sum(),inclusive=(b==0).sum(),max_abs_strict=np.max(np.abs(a)),
                         max_abs_inclusive=np.max(np.abs(b)),strict_error=np.sum(np.abs(a)),inclusive_error=np.sum(np.abs(b))))
        for k in SECTIONS:
            n=v.loc[select,'spots'].to_numpy()
            expected=old.loc[select,'edge_frac_'+str(k)].to_numpy()*n
            np.testing.assert_allclose(expected,np.rint(expected),rtol=0.,atol=1.e-7)
            observed=np.rint(expected).astype(int)
            below=v.loc[select,'under_'+str(k)].to_numpy()
            tie=v.loc[select,'equal_'+str(k)].to_numpy()
            edges.append(dict(cell=cell,threshold=k,n=int(select.sum()),spots=n.sum(),ties=tie.sum(),
                         strict=(below==observed).sum(),inclusive=(below+tie==observed).sum(),
                         max_abs_strict=np.max(np.abs(below-observed)),
                         max_abs_inclusive=np.max(np.abs(below+tie-observed))))
    t=pd.DataFrame(report);e=pd.DataFrame(edges)
    write(t,TAB/'takei_assigned_markers.tsv')
    write(e,TAB/'takei_assigned_edges.tsv')
    print(t[t.cell.eq('Granule')].to_string(index=False))
    print(e.to_string(index=False))
    if t['strict'].eq(t.n).all():
        return 'strict'
    if t.inclusive.eq(t.n).all():
        return 'inclusive'
    raise ValueError('No inclusive or strict intensity threshold reproduced all archived values')


def save_profile(frame,x,rep,rule):
    values={'spots':x.spots,'cells':x.cells}
    n=x.spots.to_numpy()
    cells=x.cells.to_numpy()
    for k in CHANNELS:
        y=x['above__'+k].to_numpy()
        if rule=='inclusive':
            y=y+x['ties__'+k].to_numpy()
        values['above__'+k]=means(y,n)
        if k in SPECIAL:
            tag='inclusive_cell__' if rule=='inclusive' else 'equal_cell__'
            values['equal_cell__'+k]=means(x[tag+k].to_numpy(),cells)
    for key in ['','cell_']:
        arrays=[]
        for label in ['di_only','both','other_only','neither']:
            token=key+'tri_'+label
            y=x[rule+'_'+token].to_numpy()
            arrays.append(y)
            values[token]=means(y,cells if key else n)
        np.testing.assert_allclose(np.sum(arrays,axis=0),cells if key else n,atol=1e-7)
    for k in SECTIONS:
        values[f'under_{k}']=x[f'under_{k}']
        values[f'equal_{k}']=x[f'equal_{k}']
    d=pd.concat([frame,pd.DataFrame(values)],axis=1)
    f=profile(rep)
    d.to_parquet(f,index=False,compression='zstd')
    return dict(rep=rep,rule=rule,rows=len(d),spots=n.sum(),path=f,sha=hash_file(f))


def main():
    rules=read(TAB/'takei_fraction_rules.tsv')
    evidence=rules[rules.test.eq('assigned')]
    assert set(evidence.cell_type)==set(TYPES)
    assert evidence.max_abs.eq(0).all(),evidence
    fields,frame=metadata('both')
    records={}
    for r,fov,path in fields:
        x=stage(r,fov,path,len(frame))
        records[r]=records[r]+x if r in records else x
    records[0]=records[1]+records[2]
    rule=verify(frame,records[0])
    print('exact marker fraction rule',rule)
    files=pd.DataFrame([save_profile(frame,x,r,rule) for r,x in records.items()])
    write(files,TAB/'takei_assigned_files.tsv')
    print(files.to_string(index=False))


if __name__=='__main__':
    main()
