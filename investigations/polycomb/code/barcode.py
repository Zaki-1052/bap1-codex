# investigations/polycomb/code/barcode.py
"""Check whether the lab's 2021 CUTANA specificity panel is detectable in a FASTQ prefix."""
from helpers import *
import argparse, gzip, re
from collections import Counter
from itertools import islice

PANEL = Path(os.environ.get('KMETSTAT_TEMPLATE', N.parent/'k_metstat_script.sh'))
def standards():
    text=PANEL.read_text()
    labels=re.findall(r'^# (\w+) \(A & B\)\n# ([ACGT]{22})\n# ([ACGT]{22})$',text,re.MULTILINE)
    names={s:(k,j) for k,a,b in labels for j,s in zip(['A','B'],[a,b])}
    assert len(names)==32
    for line in [s for s in text.splitlines() if s.startswith('for barcode in ')]:
        assert list(names)==line.split()[3:-1]
    pairs={s.encode():(k,j,'forward') for s,(k,j) in names.items()}
    for s,(k,j) in names.items():
        rev=s.translate(str.maketrans('ACGT','TGCA'))[::-1].encode()
        pairs[rev]=(k,j,'reverse')
    assert len(pairs)==64
    return pairs

def survey(accession,paths,n):
    labels=standards()
    target=re.compile(b'|'.join(labels))
    for s in labels:assert target.findall(b'T'+s+b'C')==[s]
    rows=[]
    for i,path in enumerate(paths,1):
        read_file=gzip.open if path.suffix=='.gz' else open
        matches=Counter()
        with read_file(path,'rb') as fh:
            for idx in range(n):
                head,seq,separator,qual=fh.readline(),fh.readline(),fh.readline(),fh.readline()
                assert head.startswith(b'@') and separator.startswith(b'+') and len(seq)==len(qual)>1
                matches.update(set(target.findall(seq)))
        print(accession,i,path.name,n,'barcode occurrences',sum(matches.values()),flush=True)
        for seq,(mark,a,sense) in labels.items():
            rows.append(dict(accession=accession,mate=i,n=n,mark=mark,tag=a,direction=sense,hits=matches[seq],template_sha=hash_file(PANEL)))
    d=pd.DataFrame(rows)
    write(d,TAB/(accession+'_KMetStat.tsv'))
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('run')
    p.add_argument('--n',type=int,default=100000)
    a=p.parse_args()
    x=read(TAB/'public_me3.tsv').set_index('accession').loc[a.run]
    paths=[SCRATCH/'me3'/f'{a.run}.R{i}.fastq.gz' for i in [1,2]]
    for i,f in enumerate(paths,1):assert f.stat().st_size==x[f'size{i}']
    survey(a.run,paths,a.n)
