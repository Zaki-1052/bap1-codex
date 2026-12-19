# reviews/gu_critique/collect.py
"""Independently regroup Gu mouse events by 8mer and recalculate summit means."""
from pathlib import Path
from common import R,W,C,read,write,hash_file,AUTO
import numpy as np
import pandas as pd
import json,sys,scipy,pyarrow

HERE=Path(__file__).resolve().parent
SEQ=R/'investigations/sequence/results'
RING=R/'investigations/ring_dna/results'
VAL=R/'investigations/valleys/results'
KEEP=W/'retained/sequence'
GU=W/'retained/ring_dna'
META=read(SEQ/'gu_sequencing.tsv')
WHOLE=META.gsm[:8].tolist()
SORTED=META.gsm[8:].tolist()
LI=read(VAL/'li_P39_sources.tsv').gsm.tolist()
assert WHOLE==['GSM'+str(i) for i in range(5005415,5005423)]
assert SORTED==['GSM'+str(i) for i in range(5683981,5683989)]
assert LI==['GSM'+str(i) for i in range(6346236,6346240)]
assert META.genotype.tolist()==['WT','WT','3a1KO','3a1KO','3a2KO','3a2KO','3a1dN','3a1dN']*2


def oriented(c,run,pos,allowed,codes):
    """Recompute both-strand means using sorted packed event keys."""
    root=KEEP/'em_genome'/run
    info=json.loads((root/'complete.json').read_text())
    f=root/(c+'.ev')
    assert hash_file(f)==info['sha256'][c] and info['input']['spot_count']==8000000
    t=np.fromfile(f,dtype='<u8')
    t=t[((t>>15)&1023)>0]
    _,first=np.unique(t>>15,return_index=True)
    t=t[first]
    strand_mate=t>>30
    # Summarize each genomic position, strand and mate, then retain R1 if present.
    k,start,n=np.unique(strand_mate,return_index=True,return_counts=True)
    assert (k==strand_mate[start]).all() and np.all(strand_mate[1:]>=strand_mate[:-1])
    val=np.add.reduceat((t>>10)&1,start)*100./n
    first_mate=np.r_[True,(k[1:]>>1)!=(k[:-1]>>1)]
    key=k[first_mate]>>1
    pairs=np.flatnonzero((key[:-1]>>1)==(key[1:]>>1))
    plus=key[pairs]
    assert ((plus&1)==0).all() and (plus+1==key[pairs+1]).all()
    loc=plus>>1
    idx=np.minimum(pos.searchsorted(loc),len(pos)-1)
    keep=(pos[idx]==loc)&allowed[idx]
    code=codes[idx[keep]]
    y=val[first_mate]
    a=y[pairs[keep]]
    b=y[pairs[keep]+1]
    cnt=np.bincount(code,minlength=4096)
    use=cnt>0
    return pd.DataFrame(dict(chrom=c,run=run,context_id=np.flatnonzero(use),n=cnt[use],
             plus=np.bincount(code,a,4096)[use],minus=np.bincount(code,b,4096)[use]))


def summit_values(c,x,pos):
    g=GU/'gu'/(c+'.npz')
    assert hash_file(g)==read(RING/'gu_joint.tsv').query('chrom==@c').sha256.dropna().item()
    with np.load(g) as f:
        ref=f['pos']
        assert list(f['samples'])==SORTED
        indices=ref.searchsorted(pos)
        np.testing.assert_array_equal(ref[indices],pos)
        sorted_ratios=f['values'][indices]/10.
    whole=np.column_stack([np.load(KEEP/'gu_cortex'/(s+'.npz'))[c][indices] for s in WHOLE])/10.
    lab=np.load(C/(c+'.npz'))['pos']
    j=lab.searchsorted(pos)
    np.testing.assert_array_equal(lab[j],pos)
    coverage=np.column_stack([np.load(GU/'li'/(s+'.npz'))[c][j,1] for s in LI])
    sup=coverage.min(axis=1)>=5
    orig=sorted_ratios.min(1)>=0
    valid=whole.min(1)>=0
    centers=x.center.to_numpy().astype(int)
    sets=[]
    for label,sel in [('sorted',orig),('sorted_Li',orig&sup),('joint',orig&valid),('joint_Li',orig&valid&sup)]:
        if label=='sorted_Li':
            assert sel.sum()==read(VAL/'li_P39_grid.tsv').query('chrom==@c and mode=="P39Gu"').sites.item()
        z=pos[sel]
        low=z.searchsorted(centers-200)
        high=z.searchsorted(centers+201)
        mask=low<high
        n=(high-low)[mask]
        idx=np.repeat(low[mask]-np.r_[0,n.cumsum()[:-1]],n)+np.arange(n.sum())
        assert np.all(np.abs(z[idx]-np.repeat(centers[mask],n))<=200)
        d=pd.DataFrame(dict(i=x.index[mask],support=label,sites=n))
        cols=WHOLE+SORTED if label.startswith('joint') else SORTED
        v=np.column_stack([whole[sel],sorted_ratios[sel]]) if len(cols)>8 else sorted_ratios[sel]
        assert v.min()>=0 and v.max()<=100
        d[cols]=np.add.reduceat(v[idx],np.r_[0,n.cumsum()[:-1]],axis=0)/n[:,None]
        sets.append(d)
    return pd.concat(sets,ignore_index=True)


def main():
    print(sys.version,np.__version__,pd.__version__,scipy.__version__,pyarrow.__version__,flush=True)
    for tbl,path in [(read(SEQ/'gu_cortex_grid.tsv'),KEEP/'gu_cortex'),(read(VAL/'li_P39_sources.tsv'),GU/'li')]:
        for row in tbl.itertuples():
            assert hash_file(path/(row.gsm+'.npz'))==row.sha256
    x=read(RING/'anchors.tsv.gz',usecols=['panel','chrom','row','center','ring_direction','ub_direction'])
    f=pd.read_parquet(VAL/'fate_assignments.parquet',use_threads=False)
    for a in [1,2]:
        for b in [1,2]:
            fold=f.query('cut==30 and early==@a and late==@b').reset_index(drop=True)
            for col in ['panel','row','chrom','center']:
                np.testing.assert_array_equal(fold[col],x[col])
            x[f'early_only_{a}{b}']=(fold.young_region>=0)&(fold.old_region<0)
            np.testing.assert_array_equal(x[f'early_only_{a}{b}'],fold.state.isin(['no_remnant','retained_part']))
    x=x[(x.panel.eq('ring') | x.ub_direction.eq('gain')) & x.ring_direction.isin(['gain','other'])]
    print(x.groupby('ring_direction').sum(numeric_only=True))
    strand=[];summits=[]
    for c in AUTO:
        path=KEEP/f'{c}.npz'
        assert hash_file(path)==read(SEQ/'grid.tsv').set_index('chrom').at[c,'sha256']
        with np.load(path) as g:
            pos=g['pos']
            codes=g['codes']
            allowed=(codes>=0)&(g['shifted']>=0)
        path=KEEP/f'{c}_good9.npy'
        assert hash_file(path)==read(SEQ/'cross_assembly.tsv').set_index('chrom').at[c,'sha256']
        allowed &= np.unpackbits(np.load(path),count=len(pos)).astype(bool)
        for run in META.run:
            strand.append(oriented(c,run,pos,allowed,codes))
        summits.append(summit_values(c,x[x.chrom.eq(c)],pos))
        print(c,len(summits[-1]),sum(item.n.sum() for item in strand[-16:]),flush=True)
    y=pd.concat(strand,ignore_index=True)
    stat=read(SEQ/'genomic_strands_complete_sums.tsv.gz').query('rule=="either"').set_index(['chrom','run'])
    rec=y.groupby(['chrom','run'])[['n','plus','minus']].sum().reindex(stat.index)
    np.testing.assert_allclose(rec,stat[['n','sum_plus','sum_minus']],rtol=1e-8)
    print('Reproduced n and both strand sums at all 304 library by chromosome comparisons')
    v=pd.concat(summits,ignore_index=True).merge(x,left_on='i',right_index=True,validate='m:1')
    assert not v.duplicated(['support','i']).any()
    write(y,HERE/'mouse.tsv.gz',float_format='%.10g')
    write(v,HERE/'summits.tsv.gz',float_format='%.10g')


if __name__=='__main__':main()
