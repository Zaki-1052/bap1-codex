# reviews/synthesis_partner_check/code/common.py
"""Files and reproducible records."""
import hashlib
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

HERE=Path(__file__).resolve().parents[1]
R=HERE.parents[1]
OUT=HERE/'results'
CONT=R/'investigations/gene_contacts/results'
MM=R/'reviews/synthesis_gene_check/results'
DC=R/'investigations/discordance/results'
W=Path(os.environ.get('WORK',R.parent/'work'))
L=Path(os.environ.get('LAB_2','/data2/rs_256'))/'hic/cool'
REPOS=Path(os.environ.get('REPOS',R.parent/'repos'))
TMP=Path(os.environ['TMPDIR'])
LIBS=[f'{age}_ctrl_M{i}' for age in ['P13','adult'] for i in [1,2,3]]
AUTOS=[f'chr{i}' for i in range(1,20)]
SOURCES={}
def source(path):
    if path not in SOURCES:
        with open(path,'rb') as file:
            SOURCES[path]=hashlib.file_digest(file,'sha256').hexdigest()
    return path

def table(path,**kwargs):
    source(path)
    if path.suffix=='.parquet':
        return pd.read_parquet(path,use_threads=False,**kwargs)
    return pd.read_csv(path,sep='\t',**kwargs)

def write(d,name):
    compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None
    pd.DataFrame(d).to_csv(OUT/name,index=False,sep='\t',compression=compression,na_rep='NA',float_format='%.13g')

def report(label):
    rows=[]
    for p,dig in sorted(SOURCES.items()):
        for token,root in [('research',R),('work',W),('repos',REPOS),('cool',L)]:
            if p.is_relative_to(root):
                rows.append([token,p.relative_to(root).as_posix(),p.stat().st_size,dig])
                break
        else:
            raise ValueError(p)
    write(pd.DataFrame(rows,columns=['root','path','bytes','sha256']),label+'_inputs.tsv')
