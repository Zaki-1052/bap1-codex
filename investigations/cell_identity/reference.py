# investigations/cell_identity/reference.py
"""Summarize adult atlas by cell class, region and donor. Diagnose regional dependence."""
import os
from pathlib import Path
import pandas as pd
import numpy as np

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
TMP=Path(os.environ['WORK'])/'scratch/cell_identity'
KOZ=OUT/'kozareva_groups.tsv'
focus=['Eomes','Hcrtr2','Dnmt1','Bap1','Trpc3','Plcb4','Calb2','Gabra6','Slc2a3','Zic1',
       'Galntl6','Gprin3','Rasgrf1','Grm1','Grm2','Chrm3','Kirrel3','Lmx1a']

def save(d,name):
    d.to_csv(OUT/name,index=False,sep='\t',float_format='%.10g')

def load():
    m=pd.read_table(KOZ)
    genes=(TMP/'cb_adult_mouse_genes.txt').read_text().splitlines()
    assert len(genes)==len(set(genes))==24409
    y=np.fromfile(TMP/'agg',dtype=np.uint32).reshape(2,len(m),len(genes))
    assert np.array_equal(y[0].sum(axis=1),m.umi)
    assert np.all(y[1]<=y[0]) and np.all(y[1]<=m.n_nuclei.to_numpy()[:,None])
    return m,pd.DataFrame(y[0],columns=genes),pd.DataFrame(y[1],columns=genes)

def details(m,z,d,selected):
    rows=[]
    for gene in selected:
        if gene in z.columns:
            x=m.assign(gene=gene,counts=z[gene],detected=d[gene],cpm=1e6*z[gene]/m.umi)
            rows.append(x)
    return pd.concat(rows)

if __name__=='__main__':
    m,z,d=load()
    rows=[]
    for key in ['cluster','sub','region','mouse']:
        a=z.groupby(m[key]).sum().T
        b=d.groupby(m[key]).sum().T
        save(a.reset_index(names='gene'),key+'_umi.tsv.gz')
        save(b.reset_index(names='gene'),key+'_det.tsv.gz')
    save(details(m,z,d,focus),'adult_focus.tsv.gz')
    t=pd.read_table(OUT/'sepp_umi.tsv.gz')
    u=pd.read_table(OUT/'sepp_groups.tsv',keep_default_na=False)
    stage=[]
    for k,g in u.groupby('stage'):
        s=t.set_index('symbol')[g['sample']].T.groupby(g.set_index('sample').group).sum().T
        s.columns.name=None
        s['total']=s.sum(axis=1)
        s['UBC']=s.filter(regex='^UBC_').sum(axis=1)
        stage.append(s.loc[s.index.isin(focus)].assign(stage=k).reset_index())
    save(pd.concat(stage).fillna(0),'sepp_focus.tsv')
    for gene in focus[:5]:
        x=m.assign(umis=z[gene],det=d[gene],cell=m.cluster.where(m.cluster.isin(['UBC','Granule']),'rest'))
        a=x.groupby('cell')[['n_nuclei','umi','umis','det']].sum()
        print(gene,a.assign(cpm=1e6*a.umis/a.umi,share=a.umis/a.umis.sum()).round(4).to_string())
    x=m.assign(eomes=z.Eomes,positive=d.Eomes,hcrtr2=z.Hcrtr2)
    a=x.groupby(['region','mouse','cluster'])[['n_nuclei','umi','eomes','positive','hcrtr2']].sum()
    a=a.assign(cpm=1e6*a.eomes/a.umi)
    print(a.loc[pd.IndexSlice[:,:,'Granule'],:].round(3).to_string())
