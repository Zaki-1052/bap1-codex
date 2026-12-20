# reviews/synthesis_contacts/code/check_release.py
"""Identify the released files, confirm copied lab provenance and the local links."""
from pathlib import Path
import hashlib
import re
import gzip
import sys
import importlib.metadata
import pandas as pd
import numpy as np

HERE=Path(__file__).resolve().parents[1]
checks=HERE/'checks'
for name in ['lab_sources','loop_sources']:
    metadata=pd.read_table(checks/(name+'.tsv'))
    same=0
    for item in metadata.itertuples():
        if isinstance(item.copy,str):
            f=HERE/'data/lab'/item.copy
            raw=f.read_bytes()
            if f.suffix=='.gz' and not item.path.endswith('.gz'):
                raw=gzip.decompress(raw)
            assert hashlib.sha256(raw).hexdigest()==item.sha256,item
        if '--live' in sys.argv:
            file=Path(item.path)
            if file.is_file() and hashlib.sha256(file.read_bytes()).hexdigest()==item.sha256:
                same+=1
            else:
                print('Subsequent revision or unavailable',item.path)
    print(name,len(metadata),'checked',same,'also match current shared files' if '--live' in sys.argv else 'live sources not requested')
for path in HERE.glob('*.md'):
    links=re.findall(r']\(([^)]+)\)',path.read_text())
    for link in links:
        local=link.split('#')[0]
        if local and not local.startswith('http'):
            assert (path.parent/local).exists(),(path.name,link)
    print(path.name,len(links),'links')
fit=pd.concat([pd.read_table(f) for f in checks.glob('*_fits.tsv')])
assert len(fit)==1368 and fit.worst.max()<2.e-6 and fit.total_error.max()<1.e-7
print('Maximum iterations',fit.iters.max(),'worst margin',fit.worst.max(),'max relative L1',fit.total_error.max())
time=pd.read_table(HERE/'results/short_loops.tsv')
ret=time.query('comparison=="adult" and scheme=="balanced" and panel=="both_PC"')
assert len(ret)==6
data=pd.read_table(HERE/'results/loop_membership.tsv')
s=data[(data.feature=='hub')&(data.stage=='adult')&(data.subset=='gain')].iloc[0]
assert [s['all'],s['valid'],s['both']]==[247,231,7]
grid=pd.read_table(HERE/'data/grid.tsv.gz')
assert [grid.valid.sum(),grid.hub.sum(),grid.ordinary.sum(),grid.hub_joint.sum(),grid.hub_ring.sum(),grid.hub_nohox.sum()]==[86094,430,8179,224,269,403]
for f in ['preference.png','preference.svg','preference.pdf']:
    assert (HERE/'figures'/f).stat().st_size>30000
print('Checked labels, sets and all three exports.')
