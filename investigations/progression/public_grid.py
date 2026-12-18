# investigations/progression/public_grid.py
"""Apply the independent relative acetylation and Brd4 tracks to genes, grids and peaks."""
from data import *
from bin_tracks import grid,pyBigWig
import hashlib

REF=HERE.parent/'nuclear/results'
EXT=W/'downloads/nuclear'
DEST=W/'retained/progression'
DEST.mkdir(parents=True,exist_ok=True)
FILES={'d14':'H3K27ac_IVEd14_ctrl','d8':'H3K27ac_IVEd8_ctrl','d4':'H3K27ac_IVEd4_ctrl',
       'wt_brd':'P22_Brd4_WT','etv':'H3K27ac_IVEd8_etv1-sg1-2','brd':'H3K27ac_IVEd8_brd4-sg1-2'}


def ranges():
    bins=pd.read_parquet(W/'retained/contacts/multi25.parquet',columns=COLUMNS,use_threads=False)
    r=[bins.assign(panel='grid',id=bins.chrom+'_'+bins.start.astype(str))]
    for label in ['genes','ring','ac','me3','atac','ub']:
        w='body' if label=='genes' else 'near'
        t=fetch(label,w,columns=COLUMNS+(['gene_id'] if label=='genes' else ['source_row']))
        r.append(t[COLUMNS].assign(panel=label,id=t.gene_id if label=='genes' else label+'_'+t.source_row.astype(str)))
    reg=read(HERE.parent/'long_genes/results/genes.tsv.gz')
    r.append(reg[COLUMNS].assign(panel='previous',id=reg.gid))
    y=pd.concat(r,ignore_index=True)
    assert not y.duplicated(['panel','id']).any()
    return y


def main():
    data=ranges()
    sources=read(REF/'external_marks.tsv')
    reference=read(HERE.parent/'long_genes/results/external_signal.tsv.gz')
    rows=[]
    for k,v in FILES.items():
        path=EXT/f'GSE339012_{v}.bigwig'
        digest=hash_file(path)
        assert digest==sources.loc[sources.file.eq(path.name),'sha256'].item()
        outfile=DEST/f'{k}.parquet'
        x=data[COLUMNS+['id','panel']].copy()
        if not outfile.exists():
            value=np.full(len(x),np.nan)
            with pyBigWig.open(str(path)) as bw:
                for c,idx in x.groupby('chrom').indices.items():
                    g,e,n=grid(bw,c)
                    a,b=x.start.to_numpy()[idx],x.end.to_numpy()[idx]
                    value[idx]=binned_average(g,a,b)
                    print(k,c,len(idx),e,flush=True)
            assert np.isfinite(value).all() and value.min()>-1.e-6
            x[k]=value
            x['hash']=digest
            tmp=outfile.with_suffix('.partial')
            x.to_parquet(tmp,index=False,compression='zstd')
            tmp.replace(outfile)
        r=pd.read_parquet(outfile,use_threads=False)
        assert r['hash'].eq(digest).all() and data[[*COLUMNS,'id','panel']].equals(r[[*COLUMNS,'id','panel']])
        data[k]=r[k]
        p=data[data.panel=='previous'].set_index('id').loc[reference.gid]
        error=np.max(abs(p[k].to_numpy()-reference[k].to_numpy()))
        assert error<1.e-7
        rows.append(dict(tag=k,file=str(path),checksum=digest,output=str(outfile),sha256=hash_file(outfile),
                      length=len(r),matched=len(p),maximum_error=error))
        print('verified',k,error,len(p),flush=True)
    write(pd.DataFrame(rows),TAB/'reference_sources.tsv')
    print(data.groupby('panel').size().to_string())
    write(data[data.panel!='previous'],TAB/'reference_signal.tsv.gz',float_format='%.9g')

if __name__=='__main__':main()
