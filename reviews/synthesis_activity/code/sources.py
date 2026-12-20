# research/reviews/synthesis_activity/code/sources.py
"""Recheck the normal sorted-cell series metadata and summarize the experimental groups."""
from pathlib import Path
import os
import re
import gzip
from common import write
from matrix import sha

root = Path(os.environ['WORK'])/'downloads/nuclear'
source = root/'GSE339012_family.soft.gz'
print('Input',source, 'SHA256',sha(source))
rows=[]
for part in gzip.open(source,'rt').read().split('^SAMPLE')[1:]:
    title=re.search('!Sample_title = (.+)',part).group(1)
    if not (title.startswith('H3K27ac ChIP-seq GN, ctrl, FANS, IVE+day')):continue
    age=int(re.search(r'IVE\+day(\d+)',title).group(1))
    assert 'P6 mouse pups' in part and 'mCherry+/NeuN+' in part and 'control sequences' in part
    assert 'ctrl sgRNAs in dCas9-KRAB' in part
    rows.append({'sample':re.search('!Sample_geo_accession = (.+)',part).group(1),
                 'replicate':re.search(r'rep(\d+)',title).group(1),'days_since_P6':age,'nominal_postnatal_day':age+6})
t=write(rows,'zhao_reference.tsv')
print(t.to_string(index=False))
assert t.days_since_P6.value_counts().to_dict()=={4:2,8:3,14:3}
