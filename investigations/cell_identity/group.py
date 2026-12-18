# investigations/cell_identity/group.py
"""Build barcode-aligned grouping ids. Preserve the published UBC and GC subclusters."""
from pathlib import Path
import os,hashlib
import pandas as pd
import numpy as np
base=Path(os.environ['WORK'])
tmp=base/'scratch/cell_identity'
path=base/'downloads/cell_identity/cluster_metadata.csv'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='926197067c450a72fa4a07937d4ccdf4094d4b0556ffec35ce4418ea08d9afb2'
m=pd.read_csv(path,index_col=0)
keys=(tmp/'cb_adult_mouse_barcodes.txt').read_text().splitlines()
assert m.index.is_unique and len(keys)==len(set(keys))==len(m)
print('identical order',keys==m.index.to_list())
# The author GEO and GitHub archives use different regional prefixes.
# Require exactly the same donor and cell barcode in order, plus a bijection
# of library names and later independent agreement on nGene and nUMI.
from collections import Counter
a=Counter()
for x,y in zip(keys,m.index):
    p,b=x.split('_',1)
    q,c=y.split('_',1)
    assert b==c, (x,y)
    a[(x.rsplit('_',1)[0],y.rsplit('_',1)[0])]+=1
print('region remaps',[(p,q,n) for (p,q),n in a.items() if p!=q])
assert len({p for p,q in a})==len(a)==len({q for p,q in a})
m['mouse']=m.index.str.extract(r'_([MF][0-9]+)_',expand=False)
assert not m.isnull().any().any()
m['sub']=m.subcluster.where(m.cluster.isin(['Granule','UBC']),m.cluster)
print(pd.crosstab(m.region,m.mouse))
print(pd.crosstab(m.region,m.loc[m.cluster.isin(['Granule','UBC']),'sub']))
groups=m.groupby(['cluster','sub','mouse','sex','region'],sort=True)
ids=groups.ngroup()
ids.to_csv(tmp/'key',index=False,header=False)
m[['nUMI','nGene']].to_csv(tmp/'expected',index=False,header=False,sep='\t')
g=groups.agg(n_nuclei=('cluster','size'),umi=('nUMI','sum')).reset_index()
print('groups',len(g))
assert np.array_equal(g.iloc[ids].cluster,m.cluster)
g.to_csv('results/kozareva_groups.tsv',sep='\t',index_label='group')
