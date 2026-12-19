# investigations/polycomb/code/takei_genes.py
"""Normal granule-cell nuclear environments at H3K36-associated and external long-gene panels."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from helpers import AUTO,R,TAB,find_overlaps,hash_file,read,write
from side_evidence import chromosome_draws
from takei_association import CELLS,MAIN,SECONDARY,scaled
from takei_reference import MEDIAN,FRACTION,STUDY,LOCI

LONG=R/'investigations/long_genes/results'
RNA=R/'investigations/rna/tables'
POL='RNAPIISer5-P'
SPECKLE='SF3A66'
SCORES=MAIN+SECONDARY+['RNAPIISer2-P','RYBP','mH2A1']


def candidates():
    z=read(RNA/'gencode_vM10_genes_bed_coordinates.tsv')
    z=z.rename(columns={'gene_id_unversioned':'gid','gene_symbol':'name'})
    z=z[z.chrom.isin(AUTO)].reset_index(drop=True)
    assert z.gid.is_unique
    long=read(LONG/'lab100_genes.tsv.gz',low_memory=False)
    ref=long.set_index('gid').loc[long.loc[long.main,'gid']]
    assert len(ref)==1745
    b=z.set_index('gid').loc[ref.index]
    assert b.chrom.equals(ref.chrom)
    np.testing.assert_array_equal(b.start,ref.start)
    np.testing.assert_array_equal(b.end,ref.end)
    aux=read(LONG/'lab25_genes.tsv.gz',low_memory=False)
    alt=aux[aux.main].set_index('gid',verify_integrity=True)
    b25=z.set_index('gid').loc[alt.index]
    for k in ['chrom','start','end','strand']:
        np.testing.assert_array_equal(b25[k],alt[k])
    print('lab100 main',len(ref),'lab25 main',len(alt),'shared',len(ref.index.intersection(alt.index)))
    w=read(TAB/'gene_cross_weights.tsv.gz').query("scheme=='projection'")
    short=read(TAB/'gene_location_sites.tsv.gz').set_index('landmark').loc[w.landmark]
    np.testing.assert_array_equal(short.id10,w.id10)
    assert short.ensembl.is_unique and len(short)==701
    top=z[z.gid.isin(ref.index)|z.gid.isin(alt.index)|z.gid.isin(short.ensembl)].reset_index(drop=True).copy()
    top['panel_long']=top.gid.isin(ref.index)
    top['panel_lab25']=top.gid.isin(alt.index)
    top['panel_K36']=top.gid.isin(short.ensembl)
    assert top.panel_long.sum()==1745 and top.panel_K36.sum()==701
    top=top.join(short.set_index('ensembl')[['center','tss25']].rename(columns={'center':'site'}),on='gid',validate='1:1')
    covered=top[top.panel_K36]
    assert (covered.start.le(covered.site)&covered.end.gt(covered.site)).all()
    top['length']=top.end-top.start
    weights={'K36_high':(short.ensembl,w.high.to_numpy(),w.low.to_numpy())}
    for panel in ['lab100','lab25']:
        t=read(LONG/f'{panel}_weights.tsv.gz')
        for field in ['primary','external','external_states']:
            ids=t[field].ne(0)
            s=t.loc[ids].copy()
            vals=s[field].to_numpy()
            assert s.loc[vals>0,'panel'].eq('Brd').all() and s.loc[vals<0,'panel'].eq('Etv').all()
            weights[f'{panel}_{field}']=(s.gid,np.maximum(0,vals),-np.minimum(0,vals))
    for key,(ids,h,l) in weights.items():
        np.testing.assert_allclose([h.sum(),l.sum()],[1,1])
        assert ids.is_unique and ids.isin(top.gid).all(),(key,ids[~ids.isin(top.gid)])
    return top,weights


def atlas(mode):
    src={'median':MEDIAN,'fraction':FRACTION}[mode]
    a=pd.read_parquet(src,use_threads=False)
    t=a[a.autosome&a.cell_type.eq('Granule')][['bin_id','chrom','start','end','complete','n_loci']].reset_index(drop=True)
    stats={}
    for name in CELLS:
        b=a[a.cell_type.eq(name)].set_index('bin_id').loc[t.bin_id]
        for mark in SCORES:
            vals=b[mark].to_numpy()
            assert np.isfinite(vals).all()
            stats[f'{name}_{mark}']=scaled(vals)
        stats[name+'_pol_vs_speckle']=stats[name+'_'+POL]-stats[name+'_'+SPECKLE]
    for mark in MAIN+['pol_vs_speckle']:
        x=stats['Granule_'+mark]
        stats['specific_'+mark]=x-np.mean([stats[c+'_'+mark] for c in CELLS[1:]],axis=0)
        for c in ['Purkinje','Bergmann']:
            stats[c+'_minus_GC_'+mark]=stats[c+'_'+mark]-x
    return t,pd.DataFrame(stats)


def blocks(genes,atlas):
    # Use the union of the actual profiled 25 kb segments, retaining a partial overlap in base pairs.
    targets=pd.read_parquet(LOCI,use_threads=False)
    targets=targets[targets.in_medians&targets.chrom.isin(AUTO)].reset_index(drop=True)
    ids=pd.Index(atlas.bin_id).get_indexer(targets.bin_id)
    assert ids.min()>=0
    assert np.array_equal(targets.chrom,atlas.chrom.to_numpy()[ids])
    p,q=find_overlaps(genes,targets).T
    length=(np.minimum(genes.end.to_numpy()[p],targets.end.to_numpy()[q])-
            np.maximum(genes.start.to_numpy()[p],targets.start.to_numpy()[q]))
    assert length.min()>0
    w=csr_matrix((length.astype(float),(p,ids[q])),shape=(len(genes),len(atlas)))
    possible=np.asarray(w.sum(axis=1)).ravel()
    assert (possible<=genes.length).all()
    g=genes.copy()
    g['covered']=possible
    g['fraction']=possible/g.length
    g['overlapping_bins']=np.diff(w.indptr)
    g['valid']=g.fraction.ge(.75)
    # Also identify the spatial bin of the active site and of the V25 TSS for the 701 panel.
    for pos in ['site','tss25']:
        source=pd.MultiIndex.from_frame(targets[['chrom','start']])
        index=source.get_indexer(pd.MultiIndex.from_arrays([genes.chrom,(genes[pos]//25000)*25000]))
        g[pos+'_bin']=np.where(index<0,-1,ids[index])
    normalized=w.multiply((1/np.maximum(1,possible))[:,None]).tocsr()
    np.testing.assert_allclose(np.asarray(normalized.sum(axis=1)).ravel(),(possible>0).astype(float))
    return g,normalized


def selectors(g,matrix):
    selected=g.valid.to_numpy()
    yield 'body',selected,matrix
    yield 'body_complete',g.fraction.eq(1).to_numpy(),matrix
    for name in ['site','tss25']:
        idx=g[name+'_bin'].to_numpy()
        use=(idx>=0)&g.panel_K36.to_numpy()
        q=csr_matrix((np.ones(use.sum()),(np.flatnonzero(use),idx[use])),shape=matrix.shape)
        yield name,use,q


def estimate(g,matrix,values,weights):
    windex=pd.Index(g.gid)
    result=[];support=[];units=[]
    for location,use,q in selectors(g,matrix):
        measured=q@values.to_numpy()
        for panel,(ids,h0,l0) in weights.items():
            if location in ['site','tss25'] and panel!='K36_high':
                continue
            i=windex.get_indexer(ids)
            assert i.min()>=0
            mask=use[i]
            j=i[mask]
            z=measured[j]
            h=h0[mask];l=l0[mask]
            key=dict(panel=panel,location=location)
            assert h.sum()>0 and l.sum()>0
            s=dict(**key,n_assigned=len(i),eligible=mask.sum(),upper_n=(h>0).sum(),lower_n=(l>0).sum(),
                   upper_weight=h.sum(),lower_weight=l.sum())
            h=h/h.sum();l=l/l.sum()
            # The genomic signal can be shared even for genes with non-overlapping transcript spans.
            vh=np.asarray(q[j].T@h);vl=np.asarray(q[j].T@l)
            np.testing.assert_allclose([vh.sum(),vl.sum()],[1,1])
            s.update(ess_upper=1/(h@h),ess_lower=1/(l@l),effective_bins_upper=1/(vh@vh),
                     effective_bins_lower=1/(vl@vl),common_bin_mass=np.minimum(vh,vl).sum())
            support.append(s)
            units.append(pd.DataFrame(dict(**key,gid=g.gid.to_numpy()[j],first=h,second=l)))
            draw=chromosome_draws(g.chrom.to_numpy()[j])
            zh=h@z
            zl=l@z
            np.testing.assert_allclose(zh,vh@values.to_numpy(),atol=1e-10)
            np.testing.assert_allclose(zl,vl@values.to_numpy(),atol=1e-10)
            m=draw(h[:,None]);n=draw(l[:,None])
            ok=(m[:,0]>0)&(n[:,0]>0)
            sample=draw(z*h[:,None])[ok]/m[ok]-draw(z*l[:,None])[ok]/n[ok]
            assert np.isfinite(sample).all() and ok.sum()>=.95*len(ok)
            lo,hi=np.quantile(sample,[.025,.975],axis=0)
            for k,v in enumerate(values.columns):
                result.append(dict(**key,marker=v,high=zh[k],low=zl[k],effect=zh[k]-zl[k],
                    chr_low=lo[k],chr_high=hi[k],nchrom=g.chrom.iloc[j].nunique(),n_draw=ok.sum()))
    return pd.DataFrame(result),pd.DataFrame(support),pd.concat(units,ignore_index=True)


def main(mode):
    x,w=candidates()
    a,v=atlas(mode)
    g,weights=blocks(x,a)
    print('available',g[['panel_long','panel_K36','valid','overlapping_bins','fraction']].describe(include='all').to_string(),flush=True)
    y,m,s=estimate(g,weights,v,w)
    print(m.round(3).to_string(index=False))
    print(y[(y.panel.isin(['K36_high','lab100_primary']))&y.location.eq('body')&y.marker.isin(
        ['Granule_'+k for k in MAIN+['pol_vs_speckle']]+['specific_H3K27me3','Purkinje_minus_GC_H3K27me3'])].round(3).to_string(index=False))
    val=pd.DataFrame(weights@v.to_numpy(),columns=v.columns)
    val.loc[g.covered.eq(0),:]=np.nan
    frame=pd.concat([g,val],axis=1)
    frame.to_parquet(STUDY/f'genes_{mode}.parquet',index=False,compression='zstd')
    write(frame,TAB/f'takei_gene_{mode}_values.tsv.gz')
    write(y,TAB/f'takei_gene_{mode}_effects.tsv.gz')
    write(m,TAB/f'takei_gene_{mode}_support.tsv')
    write(s,TAB/f'takei_gene_{mode}_weights.tsv.gz')


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('mode',choices=['median','fraction'])
    main(a.parse_args().mode)
