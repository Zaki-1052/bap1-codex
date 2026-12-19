# investigations/tet_reference/code/full_qc.py
"""Summarize effective support, redundant endpoints and pileups in public channels."""
from direct import ORDER,LABELS
from grid import *
import re
def main():
    rows=[];records=[]
    for run,label in zip(ORDER,LABELS):
        b=read(O/(run+'_counts.tsv'))
        a=b.groupby('mode')[['events','n_C','strands','dyads']].sum()
        assert set(b.chrom)==set(AUTO)
        log=(T/'logs'/('stream_'+run[-3:]+'.log')).read_text()
        hits=re.findall(fr'{run} mate (\d+) (\d+) spots (\d+) N-free (\d+) centered (\d+) exact (\d+) paired',log)
        assert len(hits)==2
        for mate,spots,valid,centered,exact,paired in hits:
            d=a.loc['r'+mate]
            rows.append(dict(run=run,label=label,mate=mate,spots=int(spots),no_N=int(valid),centered=int(centered),exact=int(exact),paired=int(paired),
                             retained=d.events,redundancy=1-d.events/int(paired),strands=d.strands,dyads=d.dyads,C=d.n_C))
        for ch in AUTO:
            with np.load(C/f'{ch}.npz') as f:p=f['pos']
            with np.load(K/'full'/run/f'{ch}.npz') as f:
                for key in ('r1_allpaired','r1','r2'):
                    x=f[key];y=x.sum(1)
                    ix=np.flatnonzero(y>=100)
                    if not len(ix):continue
                    d=pd.DataFrame(dict(run=run,label=label,chrom=ch,start=p[ix//2],end=p[ix//2]+2,strand=ix%2,n=y[ix],C=x[ix,1],mode=key))
                    for name,z in blacklists().items():d[name]=overlap_mask(d,z)
                    records.append(d)
    data=pd.DataFrame(rows);print(data.to_string(index=False));write(data,O/'full_support.tsv')
    hot=pd.concat(records,ignore_index=True)
    print(hot.groupby(['mode','artifact']).n.agg(['size','sum','max']))
    print(hot.nlargest(10,'n').to_string(index=False))
    write(hot,O/'pileups.tsv.gz')
if __name__=='__main__':main()
