# investigations/polycomb/code/interior.py
"""Measure disjoint, non-overlapping pieces of gene bodies and reference flanks on the shared grid."""
from neighborhood import *
from gene_units import RDIR

def main():
    genes=coordinates('genes')
    focal=read(OUT/'ub.tsv.gz')
    focal=center_window(focal[focal.valid_summit],4001)
    at=read(OUT/'atac.tsv.gz')[COLUMNS].copy()
    ac=read(OUT/'ac.tsv.gz')[COLUMNS].copy()
    islands=read(OUT/'islands.tsv.gz')[COLUMNS].copy()
    active=pd.concat([at,ac,islands],ignore_index=True)
    active.start-=2000;active.end+=2000
    blocks=[]
    tr=[f for stage,marks in MARKS.items() for m in marks for g in ('ctrl','mut') for f in tracknames(m,g,stage)]
    eco=ecolumns()
    for chrom in AUTO:
        d=pd.read_parquet(BASE/'tiles'/f'{chrom}.parquet',columns=COLUMNS+['nref','ncg']+tr+eco,use_threads=False)
        assert d.chrom.eq(chrom).all() and np.array_equal(d.start,np.arange(len(d))*1000)
        g=genes[genes.chrom==chrom].reset_index(drop=True)
        i,j=find_overlaps(d,g).T
        # Fully contained 1 kb bins clear of all other coding gene bodies and outside all candidate focal centers.
        y=counts(d,g)
        use=(y[i]==1)&(d.start.to_numpy()[i]>=g.start.to_numpy()[j]+2000)&(d.end.to_numpy()[i]<=g.end.to_numpy()[j]-2000)
        i,j=i[use],j[use]
        b=d.iloc[i]
        drop=~clean(b[COLUMNS]).clean.to_numpy()|overlap_mask(b,bed(GAPS))
        mask=overlap_mask(b,focal)
        open_region=overlap_mask(b,active)
        for name,okay in [('disjoint',~drop&~mask),('distant',~drop&~mask&~open_region)]:
            t=b[okay].copy()
            ids=j[okay]
            gst=g.iloc[ids]
            # A central ±2 kb H2AK119ub window cannot contribute to these comparisons.
            assert not overlap_mask(t,focal).any()
            assert len(t)==len(np.unique(i[okay]))
            mat=t[tr].to_numpy()
            vv=np.nan_to_num(t[eco].to_numpy(dtype=float))*t.ncg.to_numpy()[:,None]
            x=np.c_[np.ones(len(t)),t.nref,t.ncg,mat,vv]
            summed=np.zeros((len(g),x.shape[1]),float)
            np.add.at(summed,ids,x)
            keep=summed[:,0]>0
            clean_y=summed[keep];nt,nref,ncg=clean_y[:,:3].T
            cells=clean_y[:,3:3+len(tr)]/nt[:,None]
            dna=clean_y[:,3+len(tr):]/np.maximum(ncg[:,None],1)
            dna[ncg==0]=np.nan
            q=pd.DataFrame(np.c_[cells,dna],columns=tr+eco).astype('f4')
            ids=g.loc[keep,['chrom','ensembl','name','start','end']].reset_index(drop=True)
            ids=ids.assign(tiles=nt.astype(int),nref=nref.astype(int),ncg=ncg.astype(int),definition=name)
            counts_one=pd.concat([ids,summarize(q),cgsummary(q),q],axis=1)
            assert counts_one.columns.is_unique
            blocks.append(counts_one)
        print(chrom,len(g),'used disjoint or distant',len(blocks[-2]),len(blocks[-1]),flush=True)
    out=pd.concat(blocks,ignore_index=True)
    assert not out.duplicated(['ensembl','definition']).any()
    out.to_parquet(RET/'interior.parquet',index=False,compression='zstd')
    write(out.groupby(['chrom','definition']).agg(n=('tiles','size'),n5=('tiles',lambda x:sum(x>=5)),tiles=('tiles','sum'),
                                                  cg=('ncg','sum')).reset_index(),TAB/'interior_coverage.tsv')
if __name__=='__main__':
    main()
