# investigations/polycomb/code/mask_intervals.py
"""Which reference bases were masked, and where do they fall relative to the existing H3K36 contrasts?"""
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from anchors import AUTO, COLUMNS, LENGTHS, TAB, center_window, hash_file, read, write
from age_scores import broader
from mask_compare import STORE, verify_indices
from regional_grid import positions

AREAS=['inner','near','outer']
SIZE=[2,8,40]
MASK=STORE/'differences.npz'


def build_mask():
    values={}
    stats=[]
    refs=verify_indices()
    hard=Path(str(refs['hard'])+'.fa')
    full=Path(str(refs['full'])+'.fa')
    orig=read(TAB/'reference_mask_by_chrom.tsv')
    orig=orig[orig.autosome].set_index('chrom')
    assert orig.index_matches_lab.all() and orig.mismatch_not_N.eq(0).all()
    with pysam.FastaFile(str(hard)) as first, pysam.FastaFile(str(full)) as second:
        assert set(first.references)==set(second.references)
        for c in AUTO:
            a=np.frombuffer(first.fetch(c).upper().encode(),'u1')
            b=np.frombuffer(second.fetch(c).upper().encode(),'u1')
            assert len(a)==len(b)==LENGTHS[c]
            delta=a!=b
            assert np.all(a[delta]==ord('N'))
            assert delta.sum()==orig.at[c,'new_hard_mask']
            # Each consecutive run of newly masked bases becomes a half-open interval.
            change=np.flatnonzero(np.diff(np.r_[False,delta,False]))
            starts=change[::2].astype('i4')
            ends=change[1::2].astype('i4')
            assert (starts<ends).all() and np.all(ends[:-1]<starts[1:])
            assert int((ends-starts).sum())==delta.sum()
            values[c]=np.column_stack([starts,ends])
            stats.append(dict(chrom=c,bases=len(a),hard_hidden=int(delta.sum()),segments=len(starts)))
            print(c,'hidden',delta.sum(),'intervals',len(starts),flush=True)
    np.savez_compressed(MASK,**values)
    table=pd.DataFrame(stats)
    write(table,TAB/'mask_segments.tsv')
    write(pd.DataFrame([dict(path=p,sha256=hash_file(p),size=p.stat().st_size)
                        for p in [hard,full,MASK]]),TAB/'mask_segment_sources.tsv')
    return values


def get_mask():
    info=read(TAB/'mask_segment_sources.tsv')
    expected=info.loc[info.path.map(lambda f:Path(f).name==MASK.name),'sha256'].item()
    assert hash_file(MASK)==expected
    with np.load(MASK) as f:
        assert list(f)==AUTO
        return {c:f[c] for c in AUTO}


class Hidden:
    def __init__(self, mask):
        begins,ends=mask.T
        self.cumulative=np.r_[0,np.cumsum(ends-begins,dtype='i8')]
        self.ends=ends
        self.begins=np.r_[begins,np.iinfo('i4').max]

    def prefix(self, x):
        # Number of hidden reference positions strictly before position x.
        i=np.searchsorted(self.ends,x,side='right')
        quanta=np.maximum(0,np.asarray(x,dtype='i8')-self.begins[i])
        return self.cumulative[i]+quanta

    def covered(self, a, b):
        n=self.prefix(b)-self.prefix(a)
        assert np.all((n>=0)&(n<=np.asarray(b)-np.asarray(a)))
        return n

    def overlaps(self, a, b):
        return np.searchsorted(self.ends,a,side='right')<np.searchsorted(self.begins,b,side='left')


def regions():
    central=broader()
    u=center_window(central,4001)[[*COLUMNS,'landmark']]
    u=u.rename(columns={'landmark':'key'})
    y=read(TAB/'side_measures.tsv.gz')[['chrom','center','landmark']]
    assert len(y)==4437 and y.landmark.isin(u.key).all()
    blocks=[u.assign(panel='summit',region='center')]
    for side in ['left','right']:
        for area,units in zip(AREAS,SIZE,strict=True):
            a,b=positions(area,side)
            assert b-a==units
            z=pd.DataFrame(dict(key=y.landmark,chrom=y.chrom,start=1000*(y.center//1000+a),
                                end=1000*(y.center//1000+b),panel=side,region=area))
            blocks.append(z)
    genes=read(TAB/'gene_fragment_intervals.tsv.gz').rename(columns={'ensembl':'key','area':'region'})
    assert genes.key.nunique()==701
    blocks.append(genes.assign(panel='gene'))
    d=pd.concat(blocks,ignore_index=True)
    assert d.start.ge(0).all() and d.start.lt(d.end).all() and d.end.le(d.chrom.map(LENGTHS)).all()
    return d


def annotate():
    masks=build_mask()
    table=regions()
    hidden=np.zeros(len(table),dtype='i8')
    with pysam.FastaFile(str(verify_indices()['hard'])+'.fa') as ref:
        for c,i in table.groupby('chrom').indices.items():
            op=Hidden(masks[c])
            a=table.start.to_numpy()[i]
            b=table.end.to_numpy()[i]
            vals=op.covered(a,b)
            np.testing.assert_array_equal(op.overlaps(a,b),vals>0)
            for j in [len(i)//12,len(i)//3,len(i)//2,-1]:
                # All analytical windows already exclude gaps in the core FASTA.
                assert int(vals[j])==ref.fetch(c,int(a[j]),int(b[j])).upper().count('N')
            hidden[i]=vals
    table['bp']=table.end-table.start
    table['masked']=hidden
    write(table,TAB/'mask_windows.tsv.gz')
    x=table.groupby(['key','chrom','panel','region'])[['bp','masked']].sum().reset_index()
    x['hidden_fraction']=x.masked/x.bp
    assert not x.duplicated(['key','panel','region']).any()
    write(x,TAB/'mask_units.tsv.gz')
    records=[]
    for (region,panel),u in x.groupby(['region','panel']):
        records.append(dict(region=region,panel=panel,n=len(u),mean=u.hidden_fraction.mean(),q10=u.hidden_fraction.quantile(.1),
              median=u.hidden_fraction.median(),q90=u.hidden_fraction.quantile(.9),
              none=u.masked.eq(0).sum(),half=u.hidden_fraction.ge(.5).sum(),entire=u.hidden_fraction.eq(1).sum()))
    summary=pd.DataFrame(records)
    print(summary.round(4).to_string(index=False))
    write(summary,TAB/'mask_unit_summary.tsv')


if __name__=='__main__':
    annotate()
