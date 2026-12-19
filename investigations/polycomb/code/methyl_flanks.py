# investigations/polycomb/code/methyl_flanks.py
"""Freeze 3–10 kb flank coordinates, full track profiles and matching 25 kb compartment scores."""
import numpy as np
import pandas as pd

from anchors import AUTO,COLUMNS,GAPS,LENGTHS,LIB,OUT,bed,clean,hash_file,overlap_mask,read,tracknames,write
from regional_grid import BASE,positions,fetch_data,LAB
from mask_intervals import Hidden,get_mask
from methyl_export import OUT as DEST
from side_response import K36_ALL
from window_rna import LIBS

BANDS=['near','outer']
SIDES=['left','right']
PC=[f'{gt}_M{j}' for gt in ['ctrl','mut'] for j in range(1,4)]
MARKS=[('adult','me3'),('adult','k36me2'),('adult','k36me3'),('adult','ac'),('adult','ub'),
       ('adult','atac'),('adult','ring'),('P12','me3'),('P12','ac'),('P12','ub')]
TAGS={mark:('e_' if mark[0]=='P12' else '')+mark[1] for mark in MARKS}


def tracks(age,marker):
    return [k for group in ['ctrl','mut'] for k in tracknames(marker,group,age)]


def query(d):
    columns=list(dict.fromkeys([k for age,mark in MARKS for k in tracks(age,mark)]+K36_ALL))
    assert set(LAB)<=set(columns)
    source=LIB.set_index('track').loc[columns].reset_index()
    write(source,DEST/'flank_tracks.tsv')
    offset=np.r_[-50:-10,-10:-2,3:11,11:51]
    assert len(offset)==96
    keys=np.arange(len(d))
    tiles=pd.DataFrame(dict(rowid=np.repeat(keys,len(offset)),offset=np.tile(offset,len(d))))
    m=tiles.rowid.to_numpy()
    tiles['landmark']=d.landmark.to_numpy()[m]
    tiles['chrom']=d.chrom.to_numpy()[m]
    tiles['start']=1000*(d.center.to_numpy()[m]//1000+tiles.offset.to_numpy())
    tiles['end']=tiles.start+1000
    tiles['pc_start']=tiles.start//25000*25000
    tiles['pc_end']=tiles.pc_start+25000
    tiles['band']=np.where(tiles.offset.abs()<=10,'near','outer')
    tiles['side']=np.where(tiles.offset<0,'left','right')
    assert tiles.start.ge(0).all() and tiles.end.le(tiles.chrom.map(LENGTHS)).all()
    c=clean(tiles[COLUMNS])
    tiles[['artifact','cre']]=c[['artifact','cre']]
    tiles['gap']=overlap_mask(tiles,bed(GAPS))
    tiles['valid']=c.clean&~tiles.gap
    masks=get_mask()
    hidden=np.zeros(len(tiles),dtype='i8')
    library=np.empty((len(tiles),len(columns)),dtype='f4')
    for chrom,idx in tiles.groupby('chrom').indices.items():
        f=BASE/'tiles'/(chrom+'.parquet')
        q=pd.read_parquet(f,columns=[*COLUMNS,*columns],use_threads=False)
        query=tiles.iloc[idx]
        chosen=q.iloc[query.start.to_numpy()//1000]
        np.testing.assert_array_equal(chosen.start,query.start)
        np.testing.assert_array_equal(chosen.end,query.end)
        assert chosen.chrom.eq(chrom).all()
        library[idx]=chosen[columns].to_numpy()
        hidden[idx]=Hidden(masks[chrom]).covered(query.start.to_numpy(),query.end.to_numpy())
        print(chrom,len(idx),'tiles loaded',flush=True)
    assert np.isfinite(library).all() and library.min()>=0
    tiles['hidden_bp']=hidden
    pc_cols={}
    for age,tag in [('adult','pc'),('P13','e_pc')]:
        p=read(OUT/f'{age}_pc1.tsv.gz').set_index(['chrom','start'],verify_integrity=True)
        loc=pd.MultiIndex.from_arrays([tiles.chrom,tiles.pc_start])
        x=p.reindex(loc)
        valid=x.clean.eq(True).to_numpy()&x[PC].notna().all(axis=1).to_numpy()
        tiles[tag+'_available']=valid
        cols=[tag+'_'+k for k in PC]
        tiles[cols]=x[PC].to_numpy()
        pc_cols[tag]=cols
        # Check the same 25 kb indexing and source against all original center features.
        check=p.reindex(pd.MultiIndex.from_arrays([d.chrom,(d.center//25000)*25000]))
        for suffix,field in [('c','wt'),('m','mutant'),('d','delta')]:
            np.testing.assert_allclose(d[tag+'_'+suffix],check[field].where(check.clean.eq(True)),equal_nan=True)
    near=tiles.band.eq('near').to_numpy()
    z=pd.concat([tiles[near].reset_index(drop=True),pd.DataFrame(library[near],columns=columns)],axis=1)
    z.to_parquet(DEST/'flank_tiles_3_10.parquet',compression='zstd',index=False)
    return tiles,library,columns,pc_cols


def matrix_average(x,keep):
    n=keep.sum(axis=1)
    output=np.full((len(x),x.shape[2]),np.nan)
    # Keep both native coverage counts and partial means; no imputation.
    np.divide(np.where(keep[:,:,None],x,0.).sum(axis=1,dtype='f8'),n[:,None],out=output,where=n[:,None]>0)
    return output


def collect(d,tiles,lib,cols,pc_cols):
    fixed=read(DEST/'keys.tsv')
    assert d.landmark.equals(fixed.landmark)
    use=read(DEST/'keys.tsv')[['landmark','chrom','center']]
    complete=read(DEST.parent/'side_measures.tsv.gz')
    use['in_4437']=d.landmark.isin(complete.landmark)
    assert use.in_4437.sum()==4437
    bounds=read(DEST.parent/'mask_windows.tsv.gz')
    reference=fetch_data(d[['landmark','chrom','center']],LAB,BANDS)
    tables=[];qc=[]
    for band in BANDS:
        sizes=[]
        for side in [*SIDES,'both']:
            keep=tiles.band.eq(band).to_numpy()
            if side!='both':
                keep&=tiles.side.eq(side).to_numpy()
            tile=tiles[keep].reset_index(drop=True)
            n=len(d);width=len(tile)//n
            group=tile.rowid.to_numpy().reshape(n,width)
            assert np.all(group==np.arange(n)[:,None])
            valid=tile.valid.to_numpy().reshape(n,width)
            values=lib[keep].reshape(n,width,len(cols))
            normalized=matrix_average(values,valid)
            z=use.copy()
            z['region']=band
            z['side']=side
            z['expected_tiles']=width
            z['valid_tiles']=valid.sum(axis=1)
            z['complete']=valid.all(axis=1)
            if side!='both':
                z['start']=tile.start.to_numpy().reshape(n,width)[:,0]
                z['end']=tile.end.to_numpy().reshape(n,width)[:,-1]
                a,b=positions(band,side)
                np.testing.assert_array_equal(z.start,(d.center//1000+a)*1000)
                np.testing.assert_array_equal(z.end,(d.center//1000+b)*1000)
                truth=bounds[bounds.panel.eq(side)&bounds.region.eq(band)].set_index('key').loc[complete.landmark]
                t=z.set_index('landmark').loc[complete.landmark]
                for field in COLUMNS:
                    np.testing.assert_array_equal(t[field],truth[field])
                assert t.complete.all()
                sizes.append(z.valid_tiles.to_numpy())
                check,number,profile=reference[band,side]
                np.testing.assert_array_equal(z.valid_tiles,number)
                use_ref=number>0
                np.testing.assert_allclose(normalized[use_ref][:,[cols.index(k) for k in LAB]],
                       profile[use_ref],rtol=1.e-5,atol=1.e-6)
                z['adequate']=z.valid_tiles.ge(.7*width)
                np.testing.assert_array_equal(z.adequate,check)
            else:
                z['adequate']=(np.minimum(*sizes)>=.7*width/2.)
                np.testing.assert_array_equal(z.valid_tiles,np.add(*sizes))
            stats={}
            for k in ['hidden_bp','artifact','cre','gap']:
                stats[k]=tile[k].to_numpy().reshape(n,width).sum(axis=1)
            stats['hidden_fraction']=stats['hidden_bp']/(1000.*width)
            for label,pc in pc_cols.items():
                good=valid&tile[label+'_available'].to_numpy().reshape(n,width)
                signal=tile[pc].to_numpy().reshape(n,width,6)
                xp=matrix_average(signal,good)
                stats[label+'_tiles']=good.sum(axis=1)
                stats[label+'_complete']=good.all(axis=1)
                for j,k in enumerate(pc):
                    stats[k]=xp[:,j]
                stats[label+'_c']=xp[:,:3].mean(axis=1)
                stats[label+'_m']=xp[:,3:].mean(axis=1)
                stats[label+'_d']=stats[label+'_m']-stats[label+'_c']
            for marker in [*MARKS,'six']:
                names=K36_ALL if marker=='six' else tracks(*marker)
                mark='k36me2_six' if marker=='six' else TAGS[marker]
                obs=normalized[:,[cols.index(k) for k in names]].reshape(n,2,-1)
                for gi,gt in enumerate(['c','m']):
                    stats[mark+'_'+gt]=np.log2(1.+obs[:,gi]).mean(axis=1)
                    stats[mark+'_l'+gt]=obs[:,gi].mean(axis=1)
                stats[mark+'_d']=stats[mark+'_m']-stats[mark+'_c']
                stats[mark+'_ld']=stats[mark+'_lm']-stats[mark+'_lc']
                if band=='outer' and side=='both' and marker!='six':
                    for gt in ['c','m','d']:
                        np.testing.assert_allclose(stats[mark+'_'+gt],d['f_'+mark+'_'+gt],rtol=1.e-5,atol=1.e-6,equal_nan=True)
            z=pd.concat([z,pd.DataFrame(stats),pd.DataFrame(normalized,columns=cols)],axis=1)
            assert z.columns.is_unique
            if band=='outer' and side=='both':
                np.testing.assert_array_equal(z.adequate,d.f_adequate)
            if band=='near' and side=='both':
                z.to_parquet(DEST/'flank_3_10.parquet',compression='zstd',index=False)
            tables.append(z)
            qc.append(dict(region=band,side=side,n=len(z),complete=z.complete.sum(),adequate=z.adequate.sum(),
                  min_tiles=z.valid_tiles.min(),pc_complete=z.pc_complete.sum(),early_pc_complete=z.e_pc_complete.sum(),
                  complete_both_pc=(z.complete&z.pc_complete&z.e_pc_complete).sum()))
    table=pd.concat(tables,ignore_index=True)
    assert not table.duplicated(['landmark','region','side']).any()
    table.to_parquet(DEST/'flanks.parquet',compression='zstd',index=False)
    out=pd.DataFrame(qc)
    print(out.to_string(index=False),flush=True)
    write(out,DEST/'flank_qc.tsv')


if __name__=='__main__':
    data=pd.read_parquet(DEST/'d.parquet',use_threads=False)
    collect(data,*query(data))
    names=['flank_tiles_3_10.parquet','flank_3_10.parquet','flanks.parquet','flank_tracks.tsv','flank_qc.tsv']
    write(pd.DataFrame([dict(file=s,size=(DEST/s).stat().st_size,sha256=hash_file(DEST/s)) for s in names]),
          DEST/'flank_sources.tsv')

