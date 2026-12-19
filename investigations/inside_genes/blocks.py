# investigations/inside_genes/blocks.py
"""Measure total and typed CG on the exact disjoint portions of each 25 kb block."""
import sys
from time import monotonic
from pathlib import Path
import json
from common import *
sys.path.insert(0,str(R/'investigations/sequence'))
from populations import tiles
from tissue_compare import refs,matches,CORTEX,GU,LI

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
K=W/'retained/inside_genes'
POLY=R/'investigations/polycomb/results'
LAB=['T','M','H']
POOL=tiles.BIO.sample_id.tolist()
LAB_FIELDS=[f'{k}{j}' for j in range(16) for k in LAB]
PHENOTYPES=['all','depth5','visible','pooled','P39','tissues']


def archive():
    files=['me1_blocks_positions.tsv.gz','me1_blocks_parts.tsv.gz','within_orientation_initial_pairs.tsv.gz',
           'within_orientation_initial_weights.tsv.gz','coding_methyl_forms.tsv.gz']
    hashes=[]
    for name in files:
        f=POLY/name
        hashes.append(dict(file=name,bytes=f.stat().st_size,sha256=hash_file(f)))
    return pd.DataFrame(hashes)


def inputs():
    cases=read(POLY/'me1_blocks_positions.tsv.gz')
    pieces=read(POLY/'me1_blocks_parts.tsv.gz')
    assert cases.block.is_unique and len(cases)==21223 and cases.eligible.all()
    assert cases.bp.ge(20000).all() and (cases.end-cases.start).eq(25000).all()
    assert set(cases.block)==set(pieces.block)
    z=cases.set_index('block').loc[pieces.block]
    assert np.array_equal(z.chrom,pieces.chrom) and np.array_equal(z.id,pieces.id)
    assert ((z.start.values<=pieces.start.values)&(z.end.values>=pieces.end.values)).all()
    totals=pieces.groupby('block').bp.sum()
    np.testing.assert_array_equal(totals.loc[cases.block],cases.bp)
    ordered=pieces.sort_values(['chrom','start'])
    for c,p in ordered.groupby('chrom'):
        assert (p.start.values[1:]>=p.end.values[:-1]).all()
    assert (pieces.bp==pieces.end-pieces.start).all()
    assert not cases.duplicated(['id','ordinal']).any()
    for name,b in blacklists().items():cases[name]=overlap_mask(cases,b)
    cases['gap']=overlap_mask(cases,bed(tiles.GAP))
    print('block flags',cases[['gap','cre','artifact']].sum().to_dict(),flush=True)
    return cases,ordered


def membership(p,x,pos):
    # Search the first segment whose exclusive end is greater than the queried C.
    idx=p.end.to_numpy().searchsorted(pos,side='right')
    ok=idx<len(p)
    ok[ok]&=p.start.to_numpy()[idx[ok]]<=pos[ok]
    sub=np.flatnonzero(ok)
    local=pd.Index(x.block).get_indexer(p.block.to_numpy()[idx[ok]])
    assert local.min()>=0 and (p.end.values[idx[ok]]>pos[sub]).all()
    n=np.bincount(local,minlength=len(x))
    manual=pos.searchsorted(p.end)-pos.searchsorted(p.start)
    by=pd.Series(manual,index=p.block).groupby(level=0).sum()
    np.testing.assert_array_equal(n,by.loc[x.block])
    return sub,local


def ag(g,val,n):
    a=np.zeros((n,val.shape[1]))
    np.add.at(a,g,val)
    return a


def by_chrom(c,t,parts):
    x=t[t.chrom==c].copy().reset_index(drop=True)
    p=parts[parts.chrom==c]
    ref,pos,y,depth=tiles.raw(c)
    sub,g=membership(p,x,pos)
    # Verify the agent's count of all reference CpGs independently. At a
    # piece end count a CG when the plus-strand C is the last valid base.
    ref_n=ref.searchsorted(p.end)-ref.searchsorted(p.start)
    actual=pd.Series(ref_n,index=p.block).groupby(level=0).sum().loc[x.block]
    np.testing.assert_array_equal(actual,np.round(x.CG*x.bp))
    y=y[sub,:,:3].astype('f8')[:,:,[2,0,1]]
    n=depth[sub].astype('f8')
    r=100.*y/n[:,:,None]
    assert (n>0).all() and np.max(r)<=100
    loc=pos[sub]
    mask_file=W/'retained/masking'/f'{c}.npy'
    qc=read(tiles.MASK/'sequence.tsv').set_index('chrom').loc[c]
    assert hash_file(mask_file)==qc.packed
    mask=np.unpackbits(np.load(mask_file),count=LENGTHS[c])
    vis=(mask[loc]&mask[loc+1])>0
    a,coverage,u,ok,v,both=refs(c,loc)
    valid9=matches(c)[sub]
    cortex=coverage[:,:4].min(1)>=5
    common=valid9&ok&both&cortex
    modes=[('all',np.ones(len(loc),bool)),('depth5',n.min(1)>=5),('visible',vis),('pooled',np.ones(len(loc),bool)),
           ('P39',cortex),('tissues',common)]
    out=[];diag=[]
    for tag,sel in modes:
        j=g[sel]
        m=np.bincount(j,minlength=len(x))
        out_den=ag(j,n[sel],len(x))
        den=out_den if tag=='pooled' else np.broadcast_to(m[:,None],out_den.shape)
        value=100.*y[sel] if tag=='pooled' else r[sel]
        numer=ag(j,value.reshape(len(value),-1),len(x)).reshape(len(x),16,3)
        z=np.divide(numer,den[:,:,None],out=np.full((len(x),16,3),np.nan),where=den[:,:,None]>0)
        assert (np.isfinite(z).all(axis=(1,2))==(m>0)).all()
        assert np.nanmin(z)>=0 and np.nanmax(z)<100.00001
        q=pd.DataFrame(z.reshape(len(x),-1),columns=LAB_FIELDS)
        q=q.assign(block=x.block,mode=tag,n=m,mean_depth=out_den.mean(1))
        if tag=='P39' or tag=='tissues':
            names=LI[:4]
            public=a[sel,:4]
            if tag=='tissues':
                names=names+GU+CORTEX
                public=np.column_stack([public,u[sel],v[sel]])
            assert np.isfinite(public).all()
            detail=ag(j,public,len(x))
            q=pd.concat([q,pd.DataFrame(np.divide(detail,m[:,None],out=np.full(detail.shape,np.nan),
                where=m[:,None]>0),columns=names)],axis=1)
        # Direct dyad-to-interval comparison for the largest and a middle block.
        for i in [m.argmax(),np.flatnonzero(m)[len(np.flatnonzero(m))//2]]:
            subset=p[p.block==x.block.iloc[i]]
            seen=np.zeros(len(loc),bool)
            for each in subset.itertuples():seen|=(loc>=each.start)&(loc<each.end)
            use=seen&sel
            assert m[i]==use.sum()
            check=100*y[use].sum(0)/n[use].sum(0)[:,None] if tag=='pooled' else r[use].mean(0)
            np.testing.assert_allclose(check,z[i],atol=1.e-9)
        out.append(q)
        diag.append(dict(chrom=c,mode=tag,blocks=len(x),dyads=int(np.sum(m)),minimum=m.min(),median=np.median(m),
                         zero=int((m==0).sum()),n20=int((m>=20).sum())))
    return pd.concat(out,ignore_index=True),diag


def main():
    K.mkdir(exist_ok=True)
    m=archive()
    cases,pieces=inputs()
    items=[];quality=[]
    sub=R/'investigations/sequence'
    f=[Path(__file__),sub/'published.py',sub/'tissue_compare.py',sub/'results/gu_cortex_grid.tsv',
       R/'investigations/acquisition/results/tiles.tsv']
    code={q.name:hash_file(q) for q in f}
    code.update(m.set_index('file').sha256.to_dict())
    receipts=[]
    for c in AUTO:
        time=monotonic()
        loc=K/f'{c}.parquet'
        rec=loc.with_suffix('.json')
        if rec.exists():
            info=json.loads(rec.read_text())
            assert info['inputs']==code and hash_file(loc)==info['sha256']
            data=pd.read_parquet(loc,use_threads=False)
            qc=info['qc']
        else:
            data,qc=by_chrom(c,cases,pieces)
            data.to_parquet(loc,index=False,compression='zstd')
            assert data.equals(pd.read_parquet(loc,use_threads=False))
            qc=json.loads(pd.DataFrame(qc).to_json(orient='records'))
            info=dict(inputs=code,sha256=hash_file(loc),qc=qc)
            tmp=rec.with_suffix('.part');tmp.write_text(json.dumps(info,indent=2));tmp.replace(rec)
        receipts.append(dict(chrom=c,bytes=loc.stat().st_size,sha256=info['sha256']))
        print(c,len(data),qc[0]['dyads'],round(monotonic()-time,1),flush=True)
        items.append(data);quality+=qc
    assert m.equals(archive())
    p=pd.concat(items,ignore_index=True)
    assert len(p)==len(cases)*len(PHENOTYPES) and not p.duplicated(['block','mode']).any()
    print(pd.DataFrame(quality).groupby('mode')[['blocks','dyads','zero','n20']].sum(),flush=True)
    write(pd.DataFrame(receipts),TAB/'coverage_files.tsv')
    write(pd.DataFrame(quality),TAB/'support.tsv')
    write(m,TAB/'polycomb_reference.tsv')
    annotations=['id','name','chrom','start','end','block','internal','ordinal','bp','gap','cre','artifact']
    q=cases[annotations].merge(p[p['mode']=='all'],on='block',validate='1:1')
    q.to_parquet(TAB/'dna.parquet',compression='zstd',index=False)
    print(hash_file(TAB/'dna.parquet'))


if __name__=='__main__':main()
