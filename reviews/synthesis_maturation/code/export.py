# reviews/synthesis_maturation/code/export.py
"""Distribute per-window measurements and the precise matched weights behind the figure."""
from model import *
def main():
    x=par(KEEP/'verification.parquet')
    y=x[x.source.eq('he')].dropna(axis=1,how='all')
    n=y.groupby('row').size()
    p=par(D/'panel.parquet').set_index('row')
    y=y.loc[y.row.isin(n[n.eq(3)].index)].copy()
    z=par(KEEP/'verification_weights.parquet')
    z=z[z.row.isin(y.row)].copy()
    z['applied']=z.weight/z.groupby(['assignment','arm']).weight.transform('sum')
    y=y.join(p[['start','end','center','ref']],on='row',validate='many_to_one')
    y['chrom']='chr'+y.chrom.astype(str)
    y.drop(columns='source',inplace=True)
    assert set(y.row)==set(z.row)
    assert not y.isna().any(axis=None)
    assert not z.isna().any(axis=None)
    y.to_parquet(OUT/'figure_windows.parquet',index=False,compression='zstd')
    z.to_parquet(OUT/'figure_weights.parquet',index=False,compression='zstd')
    assignments=read(R/'verification/regions/assignments.tsv').set_index('column')
    labs=read(A/'libraries.tsv').set_index('sample_id').offset
    rows=[]
    for r in assignments.itertuples():
        tag={'assignment':r.Index}
        for k,l in zip(['P12_C','P12_M','adult_C','adult_M'],[r.P12_control,r.P12_mutant,r.adult_control,r.adult_mutant]):
            tag[k]='T'+str(labs[l])
        rows.append(tag)
    write(rows,'figure_ids.tsv')
    print('exported',len(y),'measurements',z.groupby('arm').row.nunique(),flush=True)
if __name__=='__main__':main()
