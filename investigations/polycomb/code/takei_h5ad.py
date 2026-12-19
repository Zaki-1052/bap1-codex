# investigations/polycomb/code/takei_h5ad.py
"""Inspect the same authors' public mRNA clustering object to interpret the granule-cell subgroups."""
import h5py
import pandas as pd

from helpers import TAB,read,write
from takei_index import STUDY,COMMIT
from takei_sources import obtain

H5_NAME='data/cerebellum/clustering/100k-002-001-cerebellum-mRNA-clustering-0430.h5ad'
SOURCE='clustering.h5ad'


def main():
    index=read(TAB/'takei_tree.tsv').set_index('path',verify_integrity=True)
    assert H5_NAME in index.index
    record=obtain(H5_NAME,SOURCE,COMMIT,index)
    print(record)
    write(pd.DataFrame([record]),TAB/'takei_mrna_source.tsv')
    print('h5py version',h5py.__version__,flush=True)
    # Read the public file as data only, without deserializing embedded analysis objects.
    with h5py.File(STUDY/SOURCE,'r') as h:
        print('root',dict(h.attrs),flush=True)
        def describe(k,obj):
            if k.count('/')>2:
                return
            if isinstance(obj,h5py.Dataset):
                print(k,'data',obj.shape,obj.dtype,dict(obj.attrs),flush=True)
                if obj.ndim==1 and k.split('/')[0] in ('obs','var'):
                    print('sample',obj[:5],flush=True)
            else:
                print(k,'group',len(obj),dict(obj.attrs),flush=True)
        h.visititems(describe)


if __name__=='__main__':
    main()
