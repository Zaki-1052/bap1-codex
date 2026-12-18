# investigations/cell_identity/sepp.py
"""Normal mouse developmental atlas, summing UMI counts with author labels intact."""
from pathlib import Path
import sys
import h5py
import hashlib
import numpy as np
import pandas as pd
from scipy import sparse

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'perturbation_rna'))
from sepp_reference import category, SOURCE, CHECKSUM, POSTNATAL

with SOURCE.open('rb') as f:
    assert hashlib.file_digest(f,'sha256').hexdigest()==CHECKSUM
with h5py.File(SOURCE,'r') as h:
    obs=pd.DataFrame({key:category(h["obs"],key).astype(str)
                      for key in ["author_stage","individual_id","author_cell_type","precisest_label"]})
    ids=h["var/_index"][:].astype(str)
    genes=category(h["var"],"feature_name").astype(str)
    z=h["X"]
    assert z.attrs["encoding-type"]=="csr_matrix"
    counts=z["data"][:]
    assert (counts>=0).all() and np.array_equal(counts,counts.astype(np.int32))
    matrix=sparse.csr_matrix((counts.astype(np.int32),z["indices"][:],z["indptr"][:]),
                             shape=tuple(z.attrs["shape"]))
    assert matrix.shape==(len(obs),len(ids))
del counts
obs['type']=np.where(obs.author_cell_type=='UBC',obs.precisest_label,obs.author_cell_type)
obs=obs.loc[obs.author_stage.isin(POSTNATAL)]
records=[]
umis=[]
for (stage,donor,group),g in obs.groupby(['author_stage','individual_id','type']):
    y=np.asarray(matrix[g.index].sum(axis=0)).ravel()
    umis.append(y)
    records.append(dict(stage=stage,donor=donor,group=group,sample='s'+str(len(records)),
                        n_nuclei=len(g),n_counts=y.sum()))
meta=pd.DataFrame(records)
assert meta.n_nuclei.sum()==len(obs)
d=pd.DataFrame(np.column_stack(umis),index=ids,columns=meta['sample'])
assert np.array_equal(d.sum(axis=0),meta.n_counts)
assert np.array_equal(d.sum(axis=1),np.asarray(matrix[obs.index].sum(axis=0)).ravel())
d.insert(0,'symbol',genes)
meta.to_csv(HERE/'results/sepp_groups.tsv',sep='\t',index=False)
d.to_csv(HERE/'results/sepp_umi.tsv.gz',sep='\t',index_label='gid')
pd.set_option('display.width',160)
print(meta[meta.group.str.startswith('UBC')].to_string(index=False))
print('Validated', d.shape, 'vs',matrix.shape)
