# investigations/tet_reference/code/library_bias.py
"""Illustrate the cost of clipping BS minus OxBS on matched raw strands.
The support is fixed within each sample, not between samples.
"""
from direct import *
import sys

def main(label):
    k={'TK':0,'WT1':2,'WT2':4}[label]
    tracks=3 if label=='TK' else 2
    frames=[]
    allq=targets()
    q=allq[allq.group.isin(['pc_late','pc_early','pc_both','long_both','long_neither','DMV','Hox','frank_late','frank_early','gc_late_pc_late'])]
    for chrom in AUTO:
        with np.load(K/f'{chrom}.npz') as f:
            p=f['p']
            pub=f['raw'][:,:,tracks].reshape(-1,2).clip(0)
        ix=list(indexsets(p,q[q.chrom==chrom]))
        ix.append((('autosomes','genome'),np.arange(len(p))))
        a,b=[np.load(K/'full'/run/f'{chrom}.npz') for run in ORDER[k:k+2]]
        for mode in ['r1','r2','r1_allpaired']:
            u=a[mode]
            v=b[mode]
            ok=(u.sum(1)>0)&(v.sum(1)>0)&np.isfinite(pub[:,0])
            m=u[:,1]/np.maximum(u.sum(1),1)
            s=v[:,1]/np.maximum(v.sum(1),1)
            for (group,win),pos in ix:
                j=(pos[:,None]*2+np.arange(2)).ravel()
                n=len(j)
                j=j[ok[j]]
                h=s[j]-m[j]
                frames.append(dict(label=label,mode=mode,chrom=chrom,group=group,window=win,n_reference=n,n=len(j),
                    single_both=((u[j].sum(1)==1)&(v[j].sum(1)==1)).sum(),
                    empirical_s=s[j].sum(),empirical_m=m[j].sum(),empirical_h=h.sum(),negative=(h<0).sum(),
                    projected=np.maximum(0,h).sum(),one_read=(s[j]*(1-m[j])).sum(),published_h=pub[j,1].sum(dtype='f8')))
        a.close();b.close()
    d=pd.DataFrame(frames)
    write(d,O/f'{label}_bias_by_chrom.tsv.gz')
    totals=d.groupby(['label','mode','group','window']).sum(numeric_only=True)
    for key in totals.columns[2:]:
        totals[key]=100*totals[key]/totals.n
    totals['projection_bias']=totals.projected-totals.empirical_h
    results=totals.reset_index()
    print(results.query("mode=='r1'").round(3).to_string(index=False))
    write(results,O/f'{label}_bias.tsv')
if __name__=='__main__':main(sys.argv[1])
