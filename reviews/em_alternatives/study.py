# reviews/em_alternatives/study.py
"""Load the verified panel and summarize repeated designs without counting P12 labels as replicates."""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import t
from primary import PAIRS, SAMPLES, decode, matrix, TAB
from common import write, read

OUT=Path(__file__).resolve().parent/'results'
assert PAIRS == ['M1','M2','F1','F2']


class Study:
    def __init__(self):
        self.frame,values,self.n,_=decode()
        self.p=values/100
        assert self.n.max()<10000
        self.y=np.rint(self.n*np.nan_to_num(self.p,nan=0.)).astype('int64')
        self.x=matrix(self.frame)
        self.a,self.tm,self.shift=self.x[:,1],self.x[:,3],self.x[:,5]
        self.chrom=self.frame.chrom.str[3:].astype(int).to_numpy()
        self.pos=self.frame.pos0.to_numpy()
        self.window=self.chrom*10**9+self.frame.start.to_numpy()
        self.nmin=self.n.min(axis=(1,2))

    def group(self,screen,name):
        f=self.frame
        if name=='background':return f.background.to_numpy()
        sampling=f.background if name=='stable' else f['tail']
        return (sampling&f[name+screen]).to_numpy()


def strata():
    for j,pair in enumerate(PAIRS):
        assert SAMPLES[j]=='ctrl_'+pair and SAMPLES[j+4]=='mut_'+pair
        opp=(j+2)%4   # opposite sex with same batch
        for h in ['1','2']:
            yield pair,j,opp,h+str(3-int(pair[1]))


def blocks(chrom,**values):
    """Sum per chromosome, producing full and delete-one-chromosome sufficient statistics."""
    assert 0<chrom.min() and chrom.max()<=19
    ans={}
    for key,vec in values.items():
        if not np.isfinite(vec).all():raise ValueError(key)
        b=np.bincount(chrom,weights=vec,minlength=20)
        ans[key]=b.sum()-b
    return ans


class Table:
    """Average over labels within pair and then pairs, always preserving omissions."""
    def __init__(self,stem,keys):
        self.data={}
        self.stem=stem
        self.keys=keys
        self.details=[]

    def add(self,index,pair,screen,statistics,**metadata):
        assert len(index)==len(self.keys) and pair[1]!=screen[1]
        row=dict(zip(self.keys,index))
        for term,z in statistics.items():
            if not np.isfinite(z).all() or z.shape!=(20,):raise ValueError((index,term,z))
            choices=self.data.setdefault((*index,term),{})
            assert (pair,screen[0]) not in choices
            choices[pair,screen[0]]=z
        self.details.append(dict(**row,pair=pair,screen=screen,**metadata,
                                 **{name:z[0] for name,z in statistics.items()}))

    def finish(self):
        rows=[]
        for idx,choices in self.data.items():
            if len(choices)!=8:raise ValueError((idx,len(choices)))
            x=np.stack([.5*(choices[p,'1']+choices[p,'2']) for p in PAIRS])
            z=x.mean(0)
            hh=t.ppf(.975,18)*np.std(z[1:])*np.sqrt(18)
            pair=x[:,0]
            assert np.allclose(pair.mean(),z[0])
            omit=(pair.sum()-pair)/3
            rows.append(dict(zip(self.keys+['metric'],idx)) |
                dict(value=z[0],chr_lo=z[0]-hh,chr_hi=z[0]+hh,
                     omit_min=omit.min(),omit_max=omit.max(),**dict(zip(PAIRS,pair))))
        result=pd.DataFrame(rows)
        write(pd.DataFrame(self.details),OUT/f'{self.stem}_screens.tsv.gz',float_format='%.12g')
        write(result,OUT/f'{self.stem}.tsv',float_format='%.12g')
        print(self.stem,len(self.details),'screens and',len(result),'summary rows')
        return result


def verify(s):
    prior=read(TAB/'sides_observed.tsv.gz')
    print('Common n, paired strata and panel eligibility')
    for pair,j,opp,screen in strata():
        use=s.group(screen,'gain')&(abs(s.a)>=2)&(s.nmin>=3)
        orient=np.sign(s.a[use])
        delta=s.p[use,j+4]-s.p[use,j]
        gap=np.mean(100*orient*(delta[:,0]-delta[:,1]))
        prev=prior.loc[(prior.group=='gain')&(prior.method=='strong')&(prior.rule=='all3')&
                       (prior.pair==pair)&(prior.screen.astype(str)==screen)]
        assert len(prev)==1 and prev.sites.iloc[0]==use.sum()
        np.testing.assert_allclose(prev.gap_change.iloc[0],gap,atol=1.e-7)
        print(pair,screen,use.sum(),gap)
    print('Recovered the eight previous strong-A supports and signed contrasts.')


if __name__=='__main__':verify(Study())
