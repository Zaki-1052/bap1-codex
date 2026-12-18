# investigations/noncg/code/marker_check.py
"""Determine whether junction-bearing H3K27ac read pairs uniquely identify a Cre locus."""
from pathlib import Path
import os
import pandas as pd
import pysam
from control_qc import OUT,RAW,rc
from pilot_extract import REF,sha256

def main():
    p=Path(os.environ['RAW'])/'src/X03453.1.fa'
    print('Cre marker',sha256(p))
    cre=''.join(p.read_text().splitlines()[1:]).upper()
    x=pd.read_csv(OUT/'puc19_flank_hashes.tsv',sep='\t')
    known=x[(x.assay=='H3K27ac')&x.evoc&(x.length>=20)].drop_duplicates(['sample','pair_num'])
    K=21
    with pysam.FastaFile(str(REF)) as ref:
        regions={'driver':cre,'Atoh1':ref.fetch('chr6',64700000,64770000).upper(),
                 'chr8':ref.fetch('chr8',49600000,49900000).upper()}
        hits={}
        for tag,seq in regions.items():
            idx=set(seq[i:i+K] for i in range(len(seq)-K+1))
            for name,g in known.groupby('sample'):
                labels=set(g.pair_num)
                found=set()
                for line in (RAW/f'{name}.tsv').read_text().splitlines():
                    key,_,_,s1,s2=line.split('\t')
                    if int(key) not in labels:continue
                    found.add(int(key))
                    for s in (s1,rc(s1),s2,rc(s2)):
                        for i in range(len(s)-K+1):
                            word=s[i:i+K]
                            if word in idx and 'N' not in word:
                                hits[(name,key,tag,i)]=word
                assert found==labels
        observed=set(hits.values())
        multiplicity={w:0 for w in observed}
        for chrom in ref.references:
            seq=ref.fetch(chrom).upper()
            for w in observed:multiplicity[w]+=seq.count(w)+seq.count(rc(w))
    rows=[]
    for tag in regions:
        r={(sample,key) for (sample,key,region,i),word in hits.items() if region==tag}
        unique={(sample,key) for (sample,key,region,i),word in hits.items() if region==tag and multiplicity[word]==1}
        rows.append(dict(reference=tag,n_pairs=len(known),pairs_with_21bp=len(r),pairs_unique_in_mm10=len(unique)))
    z=pd.DataFrame(rows)
    print(z.to_string(index=False))
    z.to_csv(OUT/'puc19_marker_check.tsv',sep='\t',index=False)
if __name__=='__main__': main()
