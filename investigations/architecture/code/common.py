# investigations/architecture/code/common.py
"""Sample IDs, common mm10 bins, and reciprocal data checks."""
import os, hashlib, sys
from pathlib import Path
import pandas as pd
import numpy as np

A,W,T,D,WORK,RESEARCH = (Path(os.environ[k]) for k in 'A W T D WORK RESEARCH'.split())
OUT=A/'results'
CR=RESEARCH/'investigations/contacts/results'
AUTOS=['chr'+str(i) for i in range(1,20)]
CHRS=AUTOS+['chrX','chrY']
LENGTH=pd.read_csv(WORK/'reference_data/mm10.fa.fai',sep='\t',header=None,index_col=0).loc[CHRS,1]
SIZE=1000000
BINS=pd.DataFrame([(c,k*SIZE) for c in CHRS for k in range((LENGTH[c]+500000)//SIZE+1)],columns=['chrom','center'])
BINS['start']=BINS.center-500000
BINS['end']=BINS.center+500000
BINS=BINS.merge(pd.read_csv(W/'mm10.cpg.1m.txt',sep='\t',names=['chrom','center','cpg']),how='left',validate='1:1')
CPG=BINS.cpg.to_numpy()
N=len(CPG)
AUT=BINS.chrom.isin(AUTOS).to_numpy()
OFF=np.r_[0,np.cumsum(BINS.groupby('chrom').size().loc[CHRS])].astype('i')
assert OFF[-1]==N
IX={(c,k):i for i,(c,k) in enumerate(zip(BINS.chrom,BINS.center))}
LIB=[age+'_'+g+'_M'+str(i) for age in ['P13','adult'] for g in ['ctrl','mut'] for i in (1,2,3)]
def write(d,name):
    d.to_csv(OUT/name,sep='\t',index=False,float_format='%.11g',na_rep='NA',
             compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)
def read(name):
    return pd.read_csv(OUT/name,sep='\t')
def meta():
    f=pd.read_excel(D/'NIHMS1985639-supplement-Table_S4.xlsx')
    f=f[(f.species=='mouse')&(f['brain region']=='cerebellum')].copy()
    assert len(f)==6432 and f['cell name'].is_unique and f.columns[12].startswith('% of intra')
    f=f.iloc[:,[0,3,5,6,9,10,11,12,13]]
    f.columns=['id','pairs','cis_pct','qc','strain','age','xa','ultra','cell']
    f=f[f.qc=='pass'].copy()
    assert len(f)==6005
    f['strain']=f.strain.str.strip()
    f['type']=f.cell.str.replace('cerebellar granule cell stage ','',regex=False).replace({
        'astrocyte':'Ast','mature oligodendrocyte':'Olig','molecular layer interneuron':'MLI',
        'Purkinje cell stage S1':'PC1','Purkinje cell stage S2':'PC2',
        'forebrain neuron stage S1':'FN1','forebrain neuron stage S2':'FN2',
        'oligodendrocyte progenitor':'OPC','microglia':'Mic'})
    f['gc']=f.type.str.fullmatch('S[1-5]')
    f['batch']=f.id.str.extract(r'cerebellum-(.*)_cell')
    f['cohort']=np.select([f.batch.str.endswith(s) for s in ('f1hybrid','diverse','purkinje')],['F','D','V'],default='B')
    assert (f.loc[f.cohort=='B','strain']=='C57BL/6J').all()
    f['sex_proxy']=np.where(f.xa<.7,'L','H')
    # Primary chronological references are non-enriched C57BL/6J only.
    f['pool']=np.where(f.gc, f.cohort+f.age.astype(int).astype(str),f.type+np.where(f.age<21,'y','m'))
    split=f.pool.isin(['B14','B56','F14','F56'])
    f.loc[split,'pool']+=f.loc[split,'sex_proxy']
    return f.set_index('id')
