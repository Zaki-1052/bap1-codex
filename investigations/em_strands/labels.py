# investigations/em_strands/labels.py
"""Supply control fields to R independent of the panel's classified groups.

Only sample choices (random 15% or 0.5%) and coordinate keys come from the
frozen panel. Recompute age and sex reference groups in R on the 500 bp
control profiles that generated the genome-wide screen.
"""
from release import *

def main():
    x,details=panel()
    tables=W/'retained/acquisition/tiles'
    r=R/'investigations/acquisition/results'
    grid=read(r/'tiles.tsv').set_index('chrom')
    meta=read(r/'libraries.tsv')
    assert meta.offset.tolist()==list(range(16))
    columns=['total'+str(k) for k in meta.loc[meta.condition=='control','offset']]
    print(meta.loc[meta.condition=='control'].to_string(index=False),flush=True)
    rows=[]
    for chrom,t in x.groupby('chrom',sort=False):
        path=tables/f'{chrom}.parquet'
        assert hash_file(path)==grid.at[chrom,'sha256']
        h=pd.read_parquet(path,columns=['start','clean','n','wide',*columns],use_threads=False).set_index('start')
        # Look up each tile from the one-based position only.
        v=h.loc[(t.pos0//500*500).to_numpy()].reset_index(drop=True)
        assert v.n.min()>=5 and v.clean.all()
        v['chrom']=chrom
        v['base']=t.pos0.to_numpy()+1
        for flag in ['tail','background']:v[flag]=t[flag].to_numpy().astype(int)
        rows.append(v.drop(columns='clean'))
    y=pd.concat(rows,ignore_index=True)
    target=read(KIT/'sites.tsv.gz')
    pd.testing.assert_frame_equal(y[['chrom','base']],target,check_dtype=False)
    output=TAB/'reference_labels.tsv.gz'
    write(y,output,float_format='%.17g')
    print(y.shape,hash_file(output),flush=True)


if __name__=='__main__':main()
