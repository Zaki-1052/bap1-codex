# reviews/synthesis_recount/code/deliver.py
"""Link and integrity check for this review."""
import re,os
from paths import *
versions()
links=0
for f in R.glob('*.md'):
    for name in re.findall(r'\]\(([^()]+)\)',f.read_text()):
        if name.startswith(('https:','http:','#')):continue
        p=f.parent/name.split('#')[0]
        assert p.exists(),(f,p)
        links+=1
print('Existing linked paths',links)
files=read(Y/'input_hashes.tsv')
for name,ref in zip(files.path,files.sha256,strict=True):
    p=INV.parent/name
    assert digest(p)==ref,name
print('Verified analysis input checksums',len(files))
done=['source','counts_review','screens','refit_final','verify_final','residual_checked','final']
for key in done:
    assert '\nexit=0\n' in (R/f'logs/{key}.log').read_text(),key
print('All completed checks confirmed')
paths=[p for p in R.rglob('*') if p.is_file() and p.name!='delivered.log' and p.name!='review.sha256']
(R/'review.sha256').write_text(''.join(f'{digest(p)}  {p.relative_to(R)}\n' for p in sorted(paths)))
print('Review files',len(paths))
