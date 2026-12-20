# reviews/synthesis_recount/code/paths.py
from pathlib import Path
import sys,os,hashlib,importlib.metadata as im
import pandas as pd
import numpy as np
import pyarrow as pa
pa.set_cpu_count(2)
pa.set_io_thread_count(2)
R=Path(__file__).resolve().parents[1]
Y=R/'results'
INV=R.parents[1]/'investigations'
D=INV/'discordance/results'
W=Path(os.environ.get('WORK',INV.parents[1]/'work'))
P=Path(os.environ.get('REPOS',INV.parents[1]/'repos'))
REF=W/'reference_data/mm10.fa'
V=INV.parent/'verification/regions'
def read(path,**opts):
    return pd.read_csv(path,sep='\t',**opts)
def write(df,name):
    df.to_csv(Y/name,sep='\t',index=False,float_format='%.11g',na_rep='NA',compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)
def digest(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def versions():
    print(sys.executable,sys.version)
    print(' '.join([k+'='+im.version(k) for k in ['pandas','numpy','scipy','pyarrow','pysam','pyBigWig']]))
    print('Analyzing',D)
def allocations():
    return pd.read_parquet(D/'balance_w.parquet',filters=[('mask','=','main'),('spec','=','group'),('model','=','control')])
def windows():
    weights=pd.read_parquet(D/'weights.parquet',filters=[('comparison','=','raw_U')])
    include=pd.read_parquet(D/'support.parquet',filters=[('windows','=',True)],columns=['row'])
    return weights.merge(include,on='row',validate='many_to_one')
def libraries():
    loc=read(INV/'acquisition/results/libraries.tsv').set_index('offset')
    labs=read(INV.parent/'manifests/evoc_samples.tsv')
    assert loc.sample_id.tolist()==labs.sample_id.tolist()
    assert loc.index.tolist()==list(range(16))
    for i,s in loc.iterrows():
        name='evoC-Bap1-'
        if i<8:name+='P12-'
        name+=('mut-' if i%8>=4 else 'ctrl-')+('M' if i%4>=2 else 'F')
        name+=('-'+str(1+i%2)) if i<8 else ('-B2' if i%2 else '')
        assert s.sample_id==name
        assert s.condition==('mutant' if i%8>=4 else 'control')
        assert s.sex==('male' if i%4>=2 else 'female')
        assert s.batch==(3 if i<8 else 1+i%2)
    return loc
