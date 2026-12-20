# investigations/discordance/code/collate_marks.py
"""Make the individual library profiles for selected panels portable."""
from regions import *
from marks import DEST,TAG

meta=read(TAB/'marks.tsv')
qc=read(TAB/'marks_qc.tsv').set_index('name')
r=pd.read_parquet(TAB/'panel.parquet')
grid=pd.concat([pd.DataFrame({'chrom':c,'start':np.arange(0,LENGTHS[c],25000)}) for c in AUTO],ignore_index=True)
counts={}
values={}
for rec in meta.itertuples():
    f=DEST/f'{rec.name}.npz'
    assert hash_file(f)==qc.loc[rec.name,'sha256']
    with np.load(f) as h:
        assert list(h['zones'])==TAG
        if rec.kind=='count':
            assert h['grid'].sum()==qc.loc[rec.name,'unique']
            counts[rec.name]=h['grid'].astype('int32')
        values[rec.name]=h['values'][r.row]
for j,z in enumerate(TAG):
    p=pd.DataFrame(dict(row=r.row.to_numpy(),**{k:v[:,j] for k,v in values.items()}))
    p.to_parquet(TAB/f'chromatin_{z}.parquet',compression='zstd',index=False)
print(len(p),len(TAG),len(meta),len(counts),len(grid))
g=pd.concat([grid,pd.DataFrame(counts)],axis=1)
g.to_parquet(TAB/'grid_counts.parquet',compression='zstd',index=False)
