# investigations/polycomb/code/takei_preview.py
"""Check the adult cerebellum bin keys and cluster roster before integrating measurements."""
import json
import numpy as np
import pandas as pd
from takei_sources import STUDY, NAMES, CLUSTERS


def run():
    d=pd.read_csv(STUDY/'annotation.csv')
    print(d.shape,d.chrom.unique())
    for key in ['name','200kb name','100kb name','paint','200kb bin']:
        print(key,d[key].nunique())
    print('locus widths',(d.end-d.start).value_counts().head(15))
    print('loci per bin',d.groupby('200kb name').size().value_counts().sort_index())
    print('discordant floor',((d.start//200000)!=d['200kb bin']).sum())
    print(d[d.start//200000!=d['200kb bin']].head().to_string(index=False))
    print(d.groupby('chrom').agg(start=('start','min'),stop=('end','max')).to_string())
    cells=pd.read_csv(STUDY/'clustering.csv')
    print(cells.shape,cells.columns.tolist())
    print(cells.groupby('doublet',dropna=False).size())
    print(cells.groupby(['leiden','doublet','rep'],dropna=False).size().unstack().to_string())
    print(cells.groupby('rep').fov.unique())
    print('duplicated cells',cells.duplicated(['rep','fov','cellID']).sum())
    dfs={k:pd.read_csv(STUDY/f'leiden_{k}.csv') for k in CLUSTERS}
    for k,y in dfs.items():
        print(k,'rows',len(y),'distinct',y['200kb name'].nunique(),'alignment',y['200kb name'].equals(dfs[CLUSTERS[0]]['200kb name']))
    base=dfs[CLUSTERS[0]]
    print('fields',base.columns.tolist())
    print('has NA',base[base.columns[base.isna().any()]].isna().sum())
    for name in NAMES:
        f=pd.read_csv(STUDY/(name.lower()+'.csv'))
        edge=pd.read_csv(STUDY/('edge_'+name.lower()+'.csv'))
        left=f[~f['200kb name'].isin(base['200kb name'])]
        right=base[~base['200kb name'].isin(f['200kb name'])]
        print(name,len(f),len(edge),'fraction-only',len(left),left['200kb name'].head().tolist(),'median-only',len(right),right['200kb name'].head().tolist())
        print('edge consistent',edge['200kb name'].equals(base['200kb name']),edge.start.equals(base.start))
    pos=d.groupby('200kb name').agg(minimum=('start','min'),maximum=('end','max'),loci=('name','size'))
    meta=pd.read_csv(STUDY/'bin_metadata.csv')
    table=base[['200kb name','start']].merge(meta[['200kb name','chrom','start','end']],on='200kb name',validate='1:1',how='left')
    table=table.merge(pos,on='200kb name',validate='1:1',how='left')
    print(table.dtypes,table.isna().sum())
    for x,y in [('start_x','start_y'),('start_x','minimum'),('end','maximum')]:
        z=table[table[x]!=table[y]]
        print('mismatch',x,y,len(z))
        print(z.head(4).to_string(index=False))
    print('retained bin locus counts',table.loci.value_counts(dropna=False))


if __name__=='__main__':
    run()
