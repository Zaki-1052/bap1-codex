# investigations/cell_identity/extract.py
"""Extract only text files from the published Kozareva adult mouse archive."""
import os,tarfile
from pathlib import Path
base=Path(os.environ['WORK'])
path=base/'downloads/cell_identity/GSE165371_cb_adult_mouse.tar.gz'
with tarfile.open(path,'r|gz') as tar:
    for file in tar:
        if file.name.endswith('.gz'):
            continue
        assert Path(file.name).name==file.name and file.size<=400*2**20
        print(file.name,file.size,flush=True)
        y=tar.extractfile(file).read()
        print(y[:400],flush=True)
        (base/'scratch/cell_identity'/file.name).write_bytes(y)
