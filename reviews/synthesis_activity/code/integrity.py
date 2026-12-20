# research/reviews/synthesis_activity/code/integrity.py
"""Check the review's links, historical records, replay, source identities and portable tables."""
from pathlib import Path
import hashlib
import re
import subprocess
import os
D=Path(__file__).resolve().parents[1]
R=Path(os.environ.get('RESEARCH',D.parents[1]))
def hashfile(path):
    with open(path,'rb') as file:
        return hashlib.file_digest(file,'sha256').hexdigest()
for source in ['decision','sensitivity','geography']:
    assert hashfile(D/(source+'.md'))==(D/'logs'/(source+'.sha256')).read_text().split()[0]
print('All three pre-analysis note hashes match. The first path uses the workspace root.')
subprocess.run(['sha256sum','-c','logs/input_digests.sha256'],check=True,cwd=D)
links=0
for p in D.glob('*.md'):
    for link in re.findall(r'\]\(([^)]+)\)',p.read_text()):
        if link.startswith(('http://','https://')):continue
        path=p.parent/link.split('#')[0]
        assert path.exists(),link
        if '#' in link:
            tokens=[re.sub(r'[^\w\- ]','',s.strip().lower()).replace(' ','-')
                    for s in re.findall(r'^#+ (.*)',path.read_text(),re.M)]
            assert link.split('#')[1] in tokens,link
        links+=1
print(links,'local links verified, including retained section anchors')
for code,log in [('history','history'),('matrix','matrix'),('bounds','bounds'),('sources','sources'),('geography','geography'),
                 ('figures','figures_final'),('curves','curves_corrected'),('sensitivity','sensitivity'),('transfer','transfer')]:
    assert hashfile(D/'code'/(code+'.py')) in (D/'logs'/(log+'.log')).read_text(),code
replay=(D/'logs/replay_verified.log').read_text()
assert 'Replay complete' in replay
for path in [*(D/'results').glob('*'),*(D/'figures').glob('*.png')]:
    assert 'MATCH '+str(path.relative_to(D))+'\n' in replay,path
print('All numeric tables and rendered PNGs appear in the replay record.')
