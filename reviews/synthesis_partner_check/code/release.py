# reviews/synthesis_partner_check/code/release.py
"""Validate local navigation, logs and independent decisions for the handoff."""
from pathlib import Path
import re
import ast
import hashlib
import importlib.metadata
import subprocess
import pandas as pd
import numpy as np

P=Path(__file__).resolve().parents[1]
print('bioframe',importlib.metadata.version('bioframe'))
for p in sorted((P/'code').glob('*.py')):
    ast.parse(p.read_text())
subprocess.run(['bash','-n','code/run.sh'],check=True)
links=[]
for md in sorted(P.glob('*.md')):
    for target in re.findall(r'\]\(([^)]+)\)',md.read_text()):
        path=(P/target).resolve()
        assert path.is_relative_to(P.parents[1]) and path.exists(),target
        links.append(target)
print(len(links),'local links')
for locator in ('portable','contacts','dna','pairs','sampling','rerank','rerank_chromosomes'):
    log=(P/'logs'/(locator+'.log')).read_text()
    assert log.splitlines()[-1].startswith('exit=0')
    for check,file in re.findall(r'^([0-9a-f]{64})  (code/\S+)',log,flags=re.M):
        path=P/file
        if locator=='sampling' and path.name=='metrics.py':
            path=P/'logs/metrics_direct.py.txt'
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        assert digest==check,(locator,file,digest,check)
    print('verified log and sources',locator)
d=P/'results'
q=pd.read_csv(d/'contact_check.tsv',sep='\t')
a=pd.read_csv(d/'dna_check.tsv',sep='\t')
s=pd.read_csv(d/'recovered.tsv.gz',sep='\t')
assert q.individual_values.sum()==14971056 and q.max_abs.max()<1.8e-6
assert a.compared.sum()==3511632 and a.max_difference.max()<1e-5
assert len(s)==900 and s.error.max()<6.1e-13
print(q.individual_values.sum(),q.max_abs.max(),a.compared.sum(),a.max_difference.max(),len(s),s.error.max())
x=pd.read_csv(d/'exact.tsv',sep='\t')
assert np.max(abs(x.lower-x.frozen_lower))<.0114
print('Reviewed summaries recovered')
