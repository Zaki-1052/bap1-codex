# reviews/mixture_critique/check_record.py
"""Check the local record for broken links and stale outputs before hand-off."""
from pathlib import Path
import re
import hashlib
import importlib.metadata
import csv
import sys
import platform

print(sys.version,platform.platform())
for package in ['numpy','scipy','pandas','pyarrow','pyBigWig','matplotlib','certifi','pysam']:
    print(package, importlib.metadata.version(package))
entries=[]
for file in sorted([*Path('.').glob('*.py'),*Path('.').glob('*.sh'),*Path('results').iterdir()]):
    if file.name=='inventory.tsv':continue
    assert file.stat().st_size>0
    sha=hashlib.sha256(file.read_bytes()).hexdigest()
    entries.append([str(file),file.stat().st_size,sha])
with open('results/inventory.tsv','w') as h:
    writer=csv.writer(h,delimiter='\t',lineterminator='\n')
    writer.writerow(['file','bytes','sha256'])
    writer.writerows(entries)
print('files',len(entries))
for page in Path('.').glob('*.md'):
    refs=re.findall(r'\]\(([^)]+)\)',page.read_text())
    for link in refs:
        target=link.split('#')[0]
        if target and '://' not in target:
            if not Path(target).exists():raise ValueError((page,link))
    print('links checked',page,len(refs))
for log in sorted(Path('logs').glob('*.log')):
    if log.name.startswith('record'):continue
    text=log.read_text()
    result=text.splitlines()[-1]
    if result!='exit_code=0':
        print('Inspect incomplete or failed attempt',log,result)
    else:
        digest,program=text.splitlines()[1].split()
        assert hashlib.sha256(Path(program).read_bytes()).hexdigest()==digest,(log,program)
        print(log,result,'hash verified')
