# synthesis/code/live_sources.py
"""Read-only comparison of archived lab Hi-C source identities to the EC2 analysis tree."""
from pathlib import Path
import hashlib
import csv
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/'reviews/synthesis_contacts/checks'
out=[]
for file in ['lab_sources.tsv','loop_sources.tsv']:
    with open(SOURCE/file) as data:
        rows=list(csv.DictReader(data,delimiter='\t'))
    for r in rows:
        expected=r['sha256']
        path=Path(r['path'])
        assert path.is_absolute() and str(path).startswith(('/data2/rs_256/','/data2/codex/','/data/rs_256/'))
        actual='absent'
        if path.is_file():
            with path.open('rb') as h:
                actual=hashlib.file_digest(h,'sha256').hexdigest()
        out.append([file,path,expected,actual,expected==actual,datetime.now(timezone.utc).isoformat()])
with (ROOT/'synthesis/data/hic_identity.tsv').open('w') as stream:
    w=csv.writer(stream,delimiter='\t',lineterminator='\n')
    w.writerow(['record','file','paper_digest','live_digest','same','observed_utc'])
    w.writerows(out)
print(len(out),'source entries',len({r[1] for r in out}),'distinct')
for row in out:
    if not row[4]:print('changed',row[1],row[2],row[3])
assert all(r[4] for r in out)
print('All listed files unchanged since the independent review.')
