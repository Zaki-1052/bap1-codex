# investigations/state_mixture/code/count.py
"""Measure shifted insertion positions and fragment midpoints on two independent coordinate sets."""
from common import *
from time import monotonic


def intervals(x,w,r):
    panels = {}
    panels['elements'] = x[['chrom','start','end']].copy()
    panels['tiles'] = w[['chrom','start','end']].copy()
    panels['tiles_kb'] = w.assign(start=w.center-500,end=w.center+500)[['chrom','start','end']]
    # The RING panel centers and windows here are identical to the valley analysis.
    panels['ring'] = r.assign(start=r.center-200,end=r.center+201)[['chrom','start','end']]
    panels['ring_kb'] = r.assign(start=r.center-500,end=r.center+501)[['chrom','start','end']]
    return pd.concat(panels, names=['panel','id']).reset_index()


def hist(pos, bounds):
    """Half-open interval counts from sorted genomic points."""
    where = np.searchsorted(pos,bounds)
    return where[:,1]-where[:,0]


def direct_check(left,span,quality,a,b):
    # Independently collapse via a set. This includes fragments beginning outside the interval.
    before = left.searchsorted(a-int(span.max()))
    after = left.searchsorted(b)
    take = slice(before,after)
    pairs = [(int(l),int(m)) for l,m,q in zip(left[take],span[take],quality[take]) if q>=30]
    unique = set(pairs)
    def ends(l,m):
        return int(a<=l+4<b) + int(a<=l+m-5<b)
    out = dict(end=sum(ends(l,m) for l,m in unique),
               end_dup=sum(ends(l,m) for l,m in pairs),
               mid=sum(a<=l+(m-1)//2<b for l,m in unique),
               end_short=sum(ends(l,m) for l,m in unique if m<100),
               end_long=sum(ends(l,m) for l,m in unique if m>=100),
               end_raw=sum(int(a<=l<b)+int(a<=l+m-1<b) for l,m in unique))
    return [out[k] for k in ASSAYS]


def count_one(z,p,chr_,length):
    left = z.left.to_numpy(dtype=np.int32)
    span = z.span.to_numpy(dtype=np.int32)
    qual = z.mapq.to_numpy()
    bounds = p[['start','end']].to_numpy(dtype=np.int32)
    assert z.ch.eq(int(chr_[3:])).all()
    assert np.all(left[1:]>=left[:-1])
    equal = left[:-1]==left[1:]
    assert np.all(span[1:][equal]>=span[:-1][equal])
    both = equal & (span[:-1]==span[1:])
    assert np.all(qual[1:][both]>=qual[:-1][both])
    assert left.min()>=0 and (left+span).max()<=length
    high = qual>=30
    unique = high&np.r_[~both,True]
    l = left[unique]
    m = span[unique]
    assert m.min()>=10,(chr_,m.min())
    right = np.sort(l+m,kind='stable')
    # lab start and exclusive end are integer boundary positions. Treat the two shifted
    # insertion locations as genomic points. A second analysis uses the unshifted outer bases.
    out = {}
    out['end'] = hist(l+4,bounds)+hist(right-5,bounds)
    out['end_dup'] = out['end']+hist(left[high&~unique]+4,bounds)+hist(
        np.sort((left+span)[high&~unique]-5,kind='stable'),bounds)
    out['end_raw'] = hist(l,bounds)+hist(right-1,bounds)
    out['mid'] = hist(np.sort(l+(m-1)//2,kind='stable'),bounds)
    short = m<100
    out['end_short'] = hist(l[short]+4,bounds)+hist(np.sort((l+m-5)[short],kind='stable'),bounds)
    out['end_long'] = out['end']-out['end_short']
    y = np.column_stack([out[key] for key in ASSAYS])
    assert y.min()>=0 and y.max()<2**31
    # One central index and the most enriched window from each panel per chromosome.
    # Compute the opposite length class directly in these checks.
    verify = []
    for ii in p.groupby('panel').indices.values():
        verify.extend([ii[len(ii)//2],ii[out['end'][ii].argmax()]])
    for i in sorted(set(verify)):
        np.testing.assert_array_equal(y[i],direct_check(left,span,qual,*bounds[i]))
    return y.astype('i4'),dict(proper=len(z),q30=int(high.sum()),unique=len(l),short=int(short.sum()),
                              checks=len(set(verify)),minimum_span=int(m.min()),maximum_span=int(m.max()))


def library(r,intervals,lengths):
    path = relocated(r.file)
    assert sha(path)==r.source
    df = parquet(path,['ch','left','span','mapq'])
    assert df.ch.is_monotonic_increasing and df.ch.min()==1 and df.ch.max()==19
    idx = np.searchsorted(df.ch,np.arange(1,21))
    out = np.full((len(intervals),len(ASSAYS)),-1,dtype=np.int32)
    counts = []
    for chr_,ii in intervals.groupby('chrom').indices.items():
        j = int(chr_[3:])-1
        y,stats = count_one(df.iloc[idx[j]:idx[j+1]],intervals.iloc[ii],chr_,lengths[chr_])
        out[ii] = y
        counts.append(dict(name=r.name,chrom=chr_,**stats))
    assert (out>=0).all()
    q = pd.DataFrame(counts)
    for stat in ['proper','q30','unique','short']:
        assert q[stat].sum()==getattr(r,stat)
    return out,q


def main():
    x = positions()
    w,r = tables()
    b = bulk()
    intervals_all = intervals(x,w,r)
    sizes = readtab(MASKS/'sequence.tsv').set_index('chrom').length.to_dict()
    t0 = monotonic()
    cube = np.empty((len(intervals_all),len(ASSAYS),len(b)),dtype=np.int32)
    qc = []
    for j,sample in enumerate(b.itertuples()):
        cube[:,:,j],q = library(sample,intervals_all,sizes)
        qc.append(q)
        print(sample.name,'unique',q['unique'].sum(),'min_span',q.minimum_span.min(),
              'elapsed seconds',round(monotonic()-t0,1),flush=True)
    write(pd.concat(qc,ignore_index=True),'count_checks.tsv')
    # Compare all 131,550 filtered 1 kb windows to the independent 250 bp bin implementation.
    known = parquet(A/'windows.parquet',['atac_d','atac_pool','atac_c'])
    m = cube[intervals_all.panel=='tiles_kb', ASSAYS.index('mid')]
    np.testing.assert_array_equal(m.sum(1),known.atac_pool)
    cpm = m*1e6/b['unique'].to_numpy()
    a = np.log2(cpm[:,~BULK].mean(1)+.25)
    delta = np.log2(cpm[:,BULK].mean(1)+.25)-a
    np.testing.assert_allclose(known.atac_c,a,atol=2e-6)
    np.testing.assert_allclose(known.atac_d,delta,atol=2e-6)
    print('Exact midpoint pool agreement at',len(m),'windows. Max log shift error',
          np.abs(delta-known.atac_d).max())
    for table,ii in intervals_all.groupby('panel').indices.items():
        for j,assay in enumerate(ASSAYS):
            if table!='elements' and assay not in ['end','mid']:
                continue
            data = pd.DataFrame(cube[ii,j,:],columns=NAMES)
            data.insert(0,'id',intervals_all.id.to_numpy()[ii])
            save(data,OUT/f'{table}_{assay}.parquet')
    print('Complete',round(monotonic()-t0,1))


if __name__=='__main__':
    main()
