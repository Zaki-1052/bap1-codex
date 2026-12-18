# investigations/noncg/code/control_qc.py
"""Check the evoC pUC19 breakpoint hypothesis in spike-independent sequencing libraries."""
import argparse
from collections import defaultdict
from pathlib import Path
import hashlib,os
import pandas as pd
import numpy as np

DEST=Path(os.environ['DEST'])
OUT=DEST/'results'
FILES=OUT/'control'
RAW=Path(os.environ['TMPDIR'])/'hits'
FA=Path(os.environ['REPOS'])/'mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa'
TARGET=''.join(FA.read_text().split('>plasmid_puc19c\n')[1].split()).upper()
assert len(TARGET)==2686
A=237
B=309
K=31
LENGTHS=[10,15,20,25,30,35,40]

def rc(s): return s.translate(str.maketrans('ATCG','TAGC'))[::-1]
def digest(s):return hashlib.sha256(s.upper().encode('ascii')).hexdigest()
def table():
    m=defaultdict(list)
    for i in range(len(TARGET)-K+1):
        m[TARGET[i:i+K]].append(i)
    return m

def find_words(r,lookup):
    return [(i,j) for i in range(0,len(r)-K+1) for j in lookup.get(r[i:i+K],[])]

def coordinates(mate,lookup):
    """Longest exact matches, deduplicated by diagonal within each read orientation."""
    result=[]
    for r in [mate,rc(mate)]:
        # Each word at a given offset induces a specific ungapped alignment.
        # Test direct matching at the two ends of the hypothesized fragment.
        matches=find_words(r,lookup)
        if not matches: continue
        for offset in set(i-j for i,j in matches if j>=A and j+K<=B):
            first,last=max(0,-offset),min(len(TARGET),len(r)-offset)
            left=first<=A and last>=A+K and r[A+offset:A+offset+K]==TARGET[A:A+K]
            right=last>=B and first<=B-K and r[B+offset-K:B+offset]==TARGET[B-K:B]
            full=left and right and r[A+offset:B+offset]==TARGET[A:B]
            out=[]
            for side,ok,ix in [('left',left,A),('right',right,B)]:
                if not ok: continue
                oriented=r[:ix+offset] if side=='left' else r[ix+offset:]
                for length in LENGTHS:
                    if len(oriented)<length: continue
                    fragment=oriented[-length:] if side=='left' else oriented[:length]
                    ref=TARGET[ix-length:ix] if side=='left' else TARGET[ix:ix+length]
                    if 'N' in fragment: continue
                    out.append((side,length,digest(fragment),fragment==ref))
            result.append((full,tuple(out)))
    return result

def scan(file):
    name=file.name.split('.summary')[0]
    summary=pd.read_csv(file,sep='\t').iloc[0]
    assay='ATAC' if name.startswith('ATAC') else 'H3K27ac'
    genotype='mut' if 'mut' in name.lower() else 'ctrl'
    lookup=table()
    counts=np.zeros(len(TARGET)-K+1,dtype=int)
    words=np.zeros_like(counts)
    results=[]
    hashes=[]
    seen=set()
    for line in (RAW/f'{name}.tsv').read_text().splitlines():
        num,na,nb,r1,r2=line.split('\t')
        assert int(num) not in seen
        seen.add(int(num))
        # Independent substring check. The htslib prescreen uses rolling words
        # across consecutive reads and may overinclude candidates at junctions
        # between unrelated records. Only whole words within one read count.
        hits=[j for r in (r1,rc(r1),r2,rc(r2)) for i,j in find_words(r,lookup)]
        if not hits: continue
        if assay=='H3K27ac': assert len(hits)==int(na)+int(nb)
        np.add.at(words,hits,1)
        counts[list(set(hits))]+=1
        region=coordinates(r1,lookup)+coordinates(r2,lookup)
        within=any(A<=j and j+K<=B for j in hits)
        full=any(match for match,h in region)
        assert within==bool(region)
        readhash=digest(r1+'|'+r2)
        data=dict(sample=name,assay=assay,genotype=genotype,pair_num=int(num),fragment_hash=readhash)
        for side,length,sha,ref in set(z for match,h in region for z in h):
            hashes.append(dict(**data,side=side,length=length,sha256=sha,reference=ref))
        results.append(dict(**data,n_words=len(hits),within=within,full=full,outside=any((j+K<=A or j>=B) for j in hits)))
    assert len(seen)==summary['any']
    if assay=='H3K27ac':
        np.testing.assert_array_equal(words,pd.read_csv(FILES/(name+'.matches.tsv'),sep='\t').n_word_matches)
    return (dict(sample=name,assay=assay,genotype=genotype,pairs=int(summary['pairs']),n_candidates=int(summary['any']),n_positive=len(results)),counts,results,hashes)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    p.add_argument('--evo-hashes',type=Path)
    opt=p.parse_args()
    sums=[]
    words={}
    reads=[]
    flanks=[]
    for file in sorted(FILES.glob('*.summary.tsv')):
        if file.stem=='mm10.summary': continue
        rec,match,hits,hashes=scan(file)
        sums.append(rec);words[rec['sample']]=match
        reads.extend(hits)
        flanks.extend(hashes)
    s=pd.DataFrame(sums).set_index('sample')
    if not opt.partial:
        assert len(s)==20 and (s.groupby(['assay','genotype']).size().to_numpy()==[6,6,4,4]).all()
    r=pd.DataFrame(reads)
    f=pd.DataFrame(flanks)
    if opt.evo_hashes:
        consensus=pd.read_csv(opt.evo_hashes,sep='\t').rename(columns={'k':'length'})
        print('evoC consensus',opt.evo_hashes,digest(opt.evo_hashes.read_text()))
        for col in ['side','length','sha256']: assert col in consensus
        keys=set(zip(consensus.side,consensus.length,consensus.sha256))
        assert {'left','right'}==set(consensus.side)
        f['evoc']=[(side,n,h) in keys for side,n,h in zip(f.side,f.length,f.sha256)]
        f['long']=f.evoc&(f.length>=20)
        s['junction20']=f.loc[f.long].groupby('sample').pair_num.nunique().reindex(s.index,fill_value=0)
        s['junction20_unique']=f.loc[f.long].groupby('sample').fragment_hash.nunique().reindex(s.index,fill_value=0)
        for side in ['left','right']:
            for n in LENGTHS:
                s[f'{side}{n}']=f.loc[(f.length==n)&f.evoc&(f.side==side)].groupby('sample').pair_num.nunique().reindex(s.index,fill_value=0)
    for flag in ['within','full','outside']:
        s[flag]=r.loc[r[flag]].groupby('sample').pair_num.nunique().reindex(s.index,fill_value=0)
        s[f'{flag}_unique']=r.loc[r[flag]].groupby('sample').fragment_hash.nunique().reindex(s.index,fill_value=0)
    w=pd.DataFrame(words)
    w.index.name='start'
    fcounts=f.groupby(['assay','genotype','side','length','sha256','reference']).agg(n_samples=('sample','nunique'),n_pairs=('pair_num','size'),n_unique=('fragment_hash','nunique')).reset_index()
    fcounts=fcounts.sort_values(['side','length','n_samples','n_unique'],ascending=[True,True,False,False])
    path=OUT if not opt.partial else Path(os.environ['TMPDIR'])
    for df,stem in [(s.reset_index(),'puc19_summary'),(w.reset_index(),'puc19_matching_pairs'),(r,'puc19_fragments'),(f,'puc19_flank_hashes'),(fcounts,'puc19_flank_counts')]:
        df.to_csv(path/(stem+'.tsv'),sep='\t',index=False)
    print(s.to_string())
    print(fcounts.loc[(fcounts.length==15)&~fcounts.reference].groupby(['assay','genotype','side']).head(3).to_string(index=False))
    print('CpG start positions inside [237,309)',[i for i in range(A,B) if TARGET[i:i+2]=='CG'])

if __name__=='__main__': main()
