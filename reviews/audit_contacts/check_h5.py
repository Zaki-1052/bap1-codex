# reviews/audit_contacts/check_h5.py
"""Confirm the old 5 x 5 input lineage against the summed matrices."""
from pathlib import Path
import sys,hashlib,os
import pandas as pd
import numpy as np
import h5py

base=Path(os.environ['REPOS'])/'mariner_hi-c/loops/outputs'
out=Path(sys.argv[1])
samples=['ctrl_M1','ctrl_M2','ctrl_M3','mut_M1','mut_M2','mut_M3']
print(sys.version,h5py.__version__,pd.__version__,np.__version__)
def source(p):
    with p.open('rb') as h: print(hashlib.file_digest(h,'sha256').hexdigest(),p)
    return p

def main():
    rows=[]
    for age,tag in [('adult','250402-late_outputs'),('P13','250831-early_outputs')]:
        candidate=pd.read_table(source(out/(age+'_candidates.tsv.gz')))
        for k in [5,10,25]:
            folder=base/tag/f'res_{k}kb'
            tab=pd.read_table(source(folder/'06_counts_matrix.tsv'),index_col=0)
            assert list(tab)==samples and tab.index.is_unique
            inputs=[]
            with h5py.File(source(folder/'05_extractedassays.h5'),'r') as f:
                def show(name,obj):
                    if isinstance(obj,h5py.Dataset):
                        print(name,obj.shape,obj.dtype)
                        if obj.shape==(5,5,6,len(tab)):
                            inputs.append(name)
                f.visititems(show)
                assert len(inputs)==1
                arr=f[inputs[0]][:].transpose(2,3,0,1)
            sums=np.nansum(arr,axis=(2,3),dtype=np.float64).T
            np.testing.assert_allclose(sums,tab.to_numpy(),atol=1e-8,rtol=0.)
            take=candidate[candidate.resolution.eq(k*1000)]
            old=tab.loc[take.old_id]
            v=old.to_numpy()
            nonint=np.abs(v-np.rint(v))>1e-6
            rows.append(dict(age=age,kb=k,input_rows=len(tab),n_nan=np.isnan(arr).sum(),max_error=np.max(abs(sums-tab.to_numpy())),
                         tested_rows=len(v),noninteger_pixels=(np.abs(arr-np.rint(arr))>1.e-6).sum(),
                         noninteger_sums=nonint.sum(),n_fractional_rows=nonint.any(axis=1).sum(),
                         n_multicandidate=(take.n>1).sum(),n_selected_by_fdr=((take.n>1)&take.historical).sum()))
    results=pd.DataFrame(rows)
    print(results.to_string(index=False))
    results.to_csv(out/'h5_sums.tsv',sep='\t',index=False)
    print('PASS')
if __name__=='__main__':main()
