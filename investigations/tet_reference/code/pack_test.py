# investigations/tet_reference/code/pack_test.py
"""Small packing test. Snapshot completed aligned records; never source final outputs here."""
import full_counts as f
from raw import calls,K
import numpy as np
run='SRR13665300'
src=f.TMP/(run+'.calls')/'chr1.ev'
tmp=f.TMP/'packing_test'
f.TMP=f.K=tmp
(tmp/'full'/run).mkdir(parents=True,exist_ok=True)
(tmp/(run+'.calls')).mkdir(exist_ok=True)
b=src.read_bytes()
dst=tmp/(run+'.calls')/'chr1.ev'
dst.write_bytes(b[:len(b)//8*8])
print(f.pack('chr1',run)[0])
d=calls(run)
strict=d.loc[(d.chr==1)&(np.fromfile(K/f'{run}.strict','u1')>0)].copy()
x=np.fromfile(dst,dtype='<u4').reshape(-1,2)
keep=x[:,0]//2**30%2==0
x=x[keep][:len(strict)]
print(len(strict),len(x))
for a,b in [(strict.pos,x[:,1]),(strict.strand,x[:,0]//2**31),(strict.y,x[:,0]//1024%2),(strict.offset-25,x[:,0]//2**25%32)]:
    print(a.to_numpy()[:5],b[:5])
    assert np.array_equal(a,b)
