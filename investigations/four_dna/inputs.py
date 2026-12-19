# investigations/four_dna/inputs.py
"""Fixed Bap1 inputs and exact window, flank, gene and distant dyad audit."""
from pathlib import Path
import hashlib
import os

import numpy as np
import pandas as pd
import pyarrow as pa

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
BASE = Path(__file__).resolve().parent
T = BASE / 'results'
R = Path(os.environ['RESEARCH'])
W = Path(os.environ['WORK'])
P = BASE.parent / 'polycomb/results'
A = BASE.parent / 'acquisition/results'
I = BASE.parent / 'inside_genes/results'
B = P / 'rebalance'
RNA = BASE.parent / 'rna/tables'
COLS = [f'{k}{j}' for j in range(16) for k in 'TMH']
ARMS = ['lowM_lowK','lowM_highK','highM_lowK','highM_highK']


def read(path):
    return pd.read_csv(path, sep='\t')


def save(a, name):
    pd.DataFrame(a).to_csv(T / name, sep='\t', index=False, na_rep='NA', float_format='%.13g')


def digest(path):
    with open(path,'rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()


def roster(panel):
    return read(P/f'methyl_keys_{panel}.tsv')


def audit():
    files = {I/'four_effects.tsv.gz', I/'four_rna_check.tsv', A/'libraries.tsv',
             P.parent/'code/cross_design.py'}
    for panel in ('genes','main'):
        files.add(P / f'methyl_disjoint_{panel}_balance.tsv')
    for directory, inventory, field in [(R,I/'four_sources.tsv','file'),
                                        (P,P/'methyl_keys_sources.tsv','file'),
                                        (B,B/'inventory.tsv','name'),
                                        (B,B/'flank_sources.tsv','file')]:
        files.add(inventory)
        for item in read(inventory).to_dict('records'):
            path = directory / item[field]
            if path.name.startswith('flank') and path.name != 'flank_tiles_3_10.parquet':
                continue
            assert digest(path) == item['sha256'], path
            files.add(path)
    save([dict(path=p.relative_to(R), bytes=p.stat().st_size, sha256=digest(p))
          for p in sorted(files)],'sources.tsv')
    libs = read(A/'libraries.tsv')
    assert libs.offset.tolist() == list(range(16))
    assert libs.stage.tolist() == ['P12']*8+['adult']*8
    assert libs.condition.tolist() == (['control']*4+['mutant']*4)*2
    assert libs.sex.tolist() == (['female']*2+['male']*2)*4
    assert libs.batch.tolist() == [3]*8+[1,2]*4
    assert libs.sample_id[:8].str[-1].tolist() == ['1','2']*4
    return libs


def counts(row, libs):
    # Independent read and ordering of counts. Verify checksums against the
    # same-CpG tile manifest and the original library roster before joining.
    path = W / 'retained/cg' / f'{row.chrom}.npz'
    assert digest(path)==row.grid
    with np.load(path) as z:
        pos=z['pos']
        assert np.array_equal(z['sample_id'], libs.sample_id) and (np.diff(pos)>0).all()
        ok=(z['rates']>=0).all((1,2))
    all_rates = []
    for age, expected in [('P12',row.p12),('adult',row.adult)]:
        path = W / 'retained/quant'/age/f'{row.chrom}.npz'
        assert digest(path)==expected
        with np.load(path) as z:
            assert np.array_equal(z['sample_id'], libs.sample_id[libs.stage.eq(age)])
            assert z['fields'].tolist()==['num_mC','num_hmC','num_modC','num_C','num_total']
            raw=z['raw'].astype(np.int32)
        assert raw.shape==(len(pos),8,5)
        depth=raw[:,:,2]+raw[:,:,3]
        ok &= (depth>0).all(axis=1)
        all_rates.append((raw,depth))
    assert ok.sum()==row.dyads
    rates=np.concatenate([a[ok][:,:,[2,0,1]] / n[ok,:,None] for a,n in all_rates],axis=1)
    assert rates.min()>=0 and rates.max()<=1 and (rates[:,:,0]+1e-12>=rates[:,:,1:].sum(2)).all()
    return pos[ok], 100*rates.reshape(-1,48)


def coordinates():
    x=roster('main')
    assert len(x)==4752 and x.landmark.is_unique
    assert ((x.center-2000==x.start)&(x.center+2001==x.end)).all()
    coords=read(I/'four_coordinates.tsv.gz')
    center=coords[coords.part=='window'].set_index('landmark').loc[x.landmark]
    assert np.array_equal(center[['chrom','start','end']], x[['chrom','start','end']])
    tiles=pd.read_parquet(B/'flank_tiles_3_10.parquet',use_threads=False,
                          columns=['landmark','chrom','start','end','offset','side','valid'])
    pos=x.set_index('landmark').loc[tiles.landmark]
    assert np.array_equal(tiles.chrom,pos.chrom)
    assert np.array_equal(tiles.start, (pos.center.values//1000+tiles.offset)*1000)
    assert (tiles.start+1000==tiles.end).all()
    assert np.array_equal(tiles.offset<0,tiles.side=='left')
    assert ((tiles.end.values<=pos.start.values)|(tiles.start.values>=pos.end.values)).all()
    assert set(abs(tiles.offset))==set(range(3,11)) and not tiles.duplicated(['landmark','offset']).any()
    q=tiles.groupby(['landmark','chrom','side']).agg(start=('start','min'),end=('end','max'),
             valid=('valid','all'),n=('offset','size')).reset_index()
    assert (q.n==8).all() and q.landmark.nunique()==len(x) and len(q)==len(x)*2
    good=q.groupby('landmark').valid.all()
    assert good.sum()==4738
    keep=['landmark','chrom','start','end','part']
    q['part']='tile'
    c=coords[coords.part.isin(['window','flank','gene','distant_body'])][keep]
    support=x[['landmark','chrom','center']].copy()
    support['tile_ok']=good.loc[x.landmark].values
    # If no other eligible summit is within 22 kb, the center and flanks
    # cannot intersect the corresponding regions of another eligible site.
    z=support.sort_values(['chrom','center'])
    gap=z.groupby('chrom').center.diff()
    support['isolated']=(gap.fillna(np.inf)>22000) & (gap.shift(-1).fillna(np.inf)>22000)
    return pd.concat([c,q[keep]],ignore_index=True),support


def measure(regions, pos, values):
    # Direct slice sums without duplicating the whole dyad-by-library array.
    seen=np.zeros(len(pos),bool)
    acc={}
    for r in regions.itertuples():
        a,b=pos.searchsorted([r.start,r.end])
        seen[a:b]=True
        if r.landmark not in acc:
            acc[r.landmark]=[0, np.zeros(48)]
        acc[r.landmark][0]+=b-a
        acc[r.landmark][1]+=values[a:b].sum(0)
    counts=np.array([n for n,_ in acc.values()])
    assert counts.min()>0
    rates=np.array([s for _,s in acc.values()])/counts[:,None]
    df=pd.DataFrame(rates,columns=COLS)
    df['landmark']=list(acc)
    df['n']=counts
    return df, seen


if __name__=='__main__':
    libs=audit()
    regions,support=coordinates()
    old=pd.read_parquet(I/'four_dna.parquet',use_threads=False).set_index(['scope','landmark'])
    measured=[]
    logs=[]
    for row in read(A/'tiles.tsv').itertuples():
        pos,values=counts(row,libs)
        part=regions[regions.chrom==row.chrom]
        covered={}
        for key,v in part.groupby('part'):
            obs,seen=measure(v,pos,values)
            covered[key]=seen
            error=None
            if key=='tile':
                measured.append(obs)
            else:
                o=old.loc[key].loc[obs.landmark]
                np.testing.assert_array_equal(o.n,obs.n)
                error=np.abs(o[COLS].to_numpy()-obs[COLS].to_numpy()).max()
                assert error<1e-8
            logs.append(dict(chrom=row.chrom,part=key,n=len(obs),calls=obs.n.sum(),unique=seen.sum(),
                             max_error=error))
        assert not (covered['distant_body'] & (covered['window'] | covered['flank'])).any()
        print(row.chrom, 'checked; unique dyads', {k:v.sum().item() for k,v in covered.items()},
              'shared window/tile',sum(covered['window']&covered['tile']),
              'shared distant/tile',sum(covered['distant_body']&covered['tile']),flush=True)
        del pos, values
    out=pd.concat(measured,ignore_index=True).merge(support,on='landmark',validate='1:1')
    assert len(out)==4752
    out.to_parquet(T/'tile.parquet',compression='zstd',index=False)
    save(logs,'raw_check.tsv')
    print(pd.DataFrame(logs).groupby('part')[['n','calls','unique']].sum())
    print('checked',digest(T/'tile.parquet'))
