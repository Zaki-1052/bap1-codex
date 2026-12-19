# investigations/sequence/support.py
"""Separate eligibility, weighting and within-stratum comparisons at the same CpGs."""
from matched import *
from slopes import PN

NAMES=['gain_ac_loss','loss_ac_loss','gain_both','gain_neither','loss_both','loss_neither','gain_ac','loss_ac']
MODELS=['P12_total','adult_total','both_total','adult_T_and_H','both_T_and_H']


def weighted(x,y,groups,weights):
    first,n=blocks(groups)
    totals=np.add.reduceat(weights,first)
    mean=np.add.reduceat(x*weights[:,None],first,axis=0)/totals[:,None]
    z=(x-np.repeat(mean,n,axis=0))*weights[:,None]
    h=np.vstack([z.T,weights])
    return np.column_stack([h@x,h.sum(1),h@y])


def pieces(x,y,g,chem):
    order=np.argsort(g*1000+chem,kind='stable')
    u=g[order];v=u*1000+chem[order]
    first,n=blocks(v)
    ok=np.repeat(n>=2,n)
    if not ok.any():return
    keep=order[ok]
    cells=v[ok]
    membership=g[keep]
    wid=np.unique(membership)
    nc=(n>=2).sum()
    select=np.flatnonzero(np.isin(g,wid))
    assert len(keep)>=2*len(wid)
    weight=np.repeat(1/n[n>=2],n[n>=2])
    d=(len(wid),nc,len(keep))
    yield 'windows',(len(wid),len(wid),len(select)),matrix(x[select],y[select],g[select])
    yield 'sites',(len(wid),len(wid),len(keep)),matrix(x[keep],y[keep],membership)
    yield 'weighted',d,weighted(x[keep],y[keep],membership,weight)
    est=weighted(x[keep],y[keep],cells,weight)
    np.testing.assert_allclose(est,matrix(x[keep],y[keep],cells),rtol=1e-8,atol=1.e-7)
    yield 'within',d,est


def extract(c,v,profiles,record):
    x,sets,pos,sub,region,code,shift,other=prepare(c,v)
    active=np.any(np.stack([t for (g,k),t in sets.items() if g in NAMES]),axis=0)
    keep=active[region]
    y=laboratory(pos,sub[keep],c)
    w=region[keep]
    b=profiles[2][0,code[keep]]
    path=KEEP/'match'/f'{c}.npz'
    table=pd.read_parquet(path.with_suffix('.parquet'),use_threads=False).set_index(['group','split','spec'])
    with np.load(path) as f:lb=f['lab']
    for e,a in FOLDS:
        key=str(e)+str(a)
        for name in MODELS:
            chem=bin_index(y,key,name)
            for group in NAMES:
                mask=sets[group,key][w]
                if not mask.any():continue
                for variant,(n1,n2,n3),vals in pieces(b[mask],y[mask],w[mask],chem[mask]):
                    if variant=='within':
                        expected=table.loc[(group,key,name)]
                        assert (expected.tiles,expected.cells,expected.dyads)==(n1,n2,n3)
                        np.testing.assert_allclose(vals,lb[expected['index']],rtol=1.e-9,atol=1.e-7)
                    record.add(vals,dict(source='lab',version=variant,spec=name,group=group,split=key,
                                         tiles=n1,cells=n2,dyads=n3))


if __name__=='__main__':
    dest=KEEP/'selection'
    dest.mkdir(exist_ok=True)
    frames=regions()
    profile=pref.load()
    hashes=read(TAB/'match_files.tsv').set_index('chrom')
    meta=[]
    for chrom in AUTO:
        time=monotonic()
        assert hash_file(KEEP/'match'/f'{chrom}.npz')==hashes.loc[chrom,'sha256']
        assert hash_file(KEEP/'match'/f'{chrom}.parquet')==hashes.loc[chrom,'index_sha256']
        out=Save(dest,chrom)
        extract(chrom,frames,profile,out)
        meta.append(out.complete())
        print(chrom,meta[-1],round(monotonic()-time,1),flush=True)
    write(pd.DataFrame(meta),TAB/'selection_files.tsv')
