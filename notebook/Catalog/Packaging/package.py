# research/notebook/Catalog/Packaging/package.py
"""Reconstruct the original 01–06 batch in memory from the organized vault."""
from collections import defaultdict
from pathlib import Path
from statistics import median
import csv


here = Path(__file__).resolve().parent
root = here.parents[2]
sources = root / 'notebook/Sources'
groups = defaultdict(list)
raw = {}
review_topics = {
    'Gene Expression': ['Merged Genes','RNA','Long Genes'],
    'Development and Cell Identity': ['Stage','Cell Identity','Direction','Alternatives','Design'],
    'DNA Chemistry': ['TET Legacy','Dyads','GST','evoC Chemistry','EM Strands','Sequence','Acquisition'],
    'Synthesis Critiques': ['Synthesis Final Critique','Synthesis Critique','Synthesis Reading'],
}
for folder in sorted(sources.glob('0[1-6] -*')):
    for p in sorted(folder.rglob('*')):
        if p.suffix not in ('.md', '.pdf'):
            continue
        data = p.read_bytes()
        assert p.name not in raw
        raw[p.name] = data
        # Preserve major reports, papers and numbered parts as independent citations.
        group = p.stem
        if folder.name[:2] in ('05','06'):
            group = ' - '.join(p.stem.split(' - ')[:2])
            for topic,labels in review_topics.items():
                if group.startswith('Review - ') and group[9:] in labels:
                    group = 'Review - '+topic
        elif p.stem in ('Ferguson Lab','Ferguson Lab Summary'):
            group = 'Ferguson Lab Background'
        elif p.parent.name in ('Literature','Discussion'):
            group = p.parent.name
        elif p.stem in ('Astra - Goal','Manifests - Grant Scope','Memory - PI Notes'):
            group = 'Research Scope and PI Notes'
        groups[group].append(p.name)
assert len(raw) == 328
print('Inputs starting with an HTML comment:', sum(d.startswith(b'<!--') for d in raw.values()))

def size(name):
    return len(raw[name].split()) if name.endswith('.md') else 0

def balance(names):
    # Combine whole notes only within one topic. Penalize deviation from 3800 words.
    bundles = [[name] for name in names]
    while True:
        choices = []
        for i,a in enumerate(bundles):
            for j in range(i):
                b = bundles[j]
                x,y = sum(map(size,a)),sum(map(size,b))
                if x+y <= 5100 and 2*x*y < 3800**2:
                    choices.append((x*y, j, i))
        if not choices:
            break
        _,j,i = min(choices)
        bundles[j].extend(bundles.pop(i))
    return bundles

out = {}
rows = []
for group,names in groups.items():
    bundles = balance(names)
    number = 0
    for bundle in bundles:
        bundle.sort(key=lambda n: ('Overview' not in n, 'Methods' in n, n))
        dest = bundle[0]
        if len(bundle)>1:
            number += 1
            dest = f'{group} - Collection {number:02}.md'
        buf = bytearray()
        for name in bundle:
            if buf:
                buf.extend(b'\n\n---\n\n')
            if name.endswith('.md') and (len(bundle)>1 or raw[name].startswith(b'<!--')):
                buf.extend(('# '+Path(name).stem+'\n\n').encode())
            start = len(buf)
            buf.extend(raw[name])
            rows.append((dest,name,start,len(buf),size(name)))
        assert dest not in out
        out[dest] = bytes(buf)
assert len(out)<=300 and len(set(n.casefold() for n in out))==len(out)
assert all(not data.startswith(b'<') for data in out.values())
sizes = sorted(len(d.split()) for n,d in out.items() if n.endswith('.md'))
print('Upload files:',len(out),'Markdown words:',sum(sizes))
print('Markdown min, median, max:',min(sizes),median(sizes),max(sizes))
print('Under 1000 words before and after:',sum(size(n)<1000 for n in raw if n.endswith('.md')),sum(w<1000 for w in sizes))
print('Between 2000 and 5100 words:',sum(2000<=w<=5100 for w in sizes))
with (here/'contents.tsv').open(newline='') as f:
    recorded = list(csv.reader(f,delimiter='\t'))[1:]
assert recorded == [list(map(str,row)) for row in rows]
print('Verified the 01–06 groupings and byte ranges against contents.tsv.')
