# investigations/acquisition/normalization.py
"""Alternate library scaling at fixed genomic intervals, independent of the histone peak lists."""
from midpoints import *
import subprocess
import tempfile

SIZE=5000
assert SIZE%STEP==0
BIN=Path(os.environ['MARINER'])/'bin/Rscript'


def clean_regions(c):
    n=LENGTHS[c]//SIZE
    x=np.arange(n)*SIZE
    ok=np.ones(n,bool)
    for df in [*blacklists().values(),bed(GAP)]:
        y=df[df.chrom==c]
        ok&=~overlaps(x,x+SIZE,y.start,y.end)
    return ok


def compute(sub,clean):
    # Mean or minimum depth cutoffs could change TMM. Use all nonblacklisted, full-width 5 kb tiles.
    n_each=SIZE//STEP
    counts=[]
    for s in sub.itertuples():
        f=DEST/s.filename
        assert hash_file(f)==s.sha256
        reader=pq.ParquetFile(f)
        assert reader.num_row_groups==19
        sums=[]
        for i,c in enumerate(AUTO):
            raw=reader.read_row_group(i,columns=['unique'],use_threads=False)['unique'].to_numpy()
            valid=raw[:n_each*len(clean[c])].reshape(-1,n_each)
            vals=valid[clean[c]].sum(axis=1,dtype=np.int32)
            sums.append(vals)
        counts.append(np.concatenate(sums))
    return np.column_stack(counts)


def main():
    parser=ArgumentParser()
    parser.add_argument('set',choices=['base','me1','ub','full_ac','full_ub'])
    key=parser.parse_args().set
    meta=read(TAB/f'counts_{key}.tsv')
    ok={c:clean_regions(c) for c in AUTO}
    rows=[]
    program=BASE/'normalization.R'
    print('R script',hash_file(program),flush=True)
    folder=W/'scratch/acquisition'
    folder.mkdir(exist_ok=True)
    for mark,z in meta.groupby('mark',sort=False):
        y=compute(z,ok)
        assert y.shape==(sum(int(i.sum()) for i in ok.values()),len(z))
        z=z[['sample','mark','gt','included','unique']].copy()
        z['total_retained']=y.sum(0)
        assert np.all(z.total_retained<=z['unique']) and y.min()>=0
        z['bins']=len(y)
        for scope,q in [('main',z.included),('extra',z.included.notna())]:
            if scope=='extra' and z.included.all():continue
            with tempfile.TemporaryDirectory(dir=folder,prefix='lib_') as tmp:
                d=Path(tmp)
                write(z[q],d/'meta.tsv')
                y[:,q.to_numpy()].T.astype('<i4').tofile(d/'counts.bin')
                cmd=[str(BIN),'--vanilla',str(program),str(d)]
                print(mark,scope,cmd,flush=True)
                subprocess.run(cmd,check=True,cwd=d)
                out=read(d/'results.tsv')
                assert out['sample'].tolist()==z.loc[q,'sample'].tolist()
                np.testing.assert_array_equal(out.total_retained,z.loc[q,'total_retained'])
                assert np.all(out[['TMM','TMMwsp']]>0)
                rows.append(out.assign(scope=scope))
    write(pd.concat(rows,ignore_index=True),TAB/f'scales_{key}.tsv',float_format='%.12g')


if __name__=='__main__':main()
