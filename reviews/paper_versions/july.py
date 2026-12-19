# reviews/paper_versions/july.py
"""Does a repeated-prefix placement predict the older artwork's candidate run?"""
from pathlib import Path
from collections import Counter
from functools import cache
import argparse
import bioframe as bf
import numpy as np
import pandas as pd
from sources import bed, C

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--root', type=Path, default=Path('/data2/rs_256'))
parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent)
args = parser.parse_args()
folder = args.root/'workdir/overlap/runs/260720_Fig1_HM_in_structure'
mask = bed(args.root/'hic/cool/paper/reference/masks/mm10_permutation_mask.bed')


@cache
def load(name):
    data = bed(folder/'beds'/f'{name}.bed')
    return data[bf.count_overlaps(data,mask)['count']==0].reset_index(drop=True)


space = bf.merge(load('HM_space_consensus'))[C]
print('July footprint bp',sum(space.end-space.start),'components',len(space),'numpy',np.__version__)
ends = {k:g.end.to_numpy() for k,g in space.groupby('chrom')}


@cache
def probability(name, width):
    # For each chromosome prefix [0,E), valid starts are [0,E-width+1).
    # A target [a,b) is hit by integer starts in [a-width+1,b).
    # Count coverage of each prefix by this start set using its integral at the right edge.
    target = load(name)
    numerator, denominator = 0, 0
    for chrom, e in ends.items():
        stops = np.maximum(e-width+1,0)
        denominator += stops.sum()
        t = target[target.chrom==chrom].sort_values('start')
        if t.empty:
            continue
        right = np.maximum.accumulate(t.end.to_numpy())
        left = np.maximum(t.start.to_numpy()-width+1,np.r_[0,right[:-1]])
        integral = np.r_[0,np.cumsum(right-left)]
        n = np.searchsorted(right,stops)
        partial = np.maximum(0,stops-np.r_[left,right[-1]+max(stops)][n])
        numerator += (integral[n]+partial).sum()
    return numerator/denominator


data = pd.read_csv(folder/'Fig1_HM_in_loops/Fig1_HM_in_loops_combined_results.csv')
rows = []
for r in data.itertuples():
    q = load(r.QuerySet)
    hits = sum(bf.count_overlaps(q,load(r.TargetSet))['count']>0)
    assert hits==r.observed
    mu = sum(n*probability(r.TargetSet,w) for w,n in Counter(q.end-q.start).items())
    rows.append(dict(query=r.QuerySet,target=r.TargetSet,query_n=len(q),observed=hits,
                     mean_perm=r.mean_perm,sd_perm=r.sd_perm,prefix_mean=mu,
                     difference_in_MC_SE=(r.mean_perm-mu)*100/r.sd_perm,
                     discordant_z=r.log2OR*r.z<0,padj=r.padj))
d=pd.DataFrame(rows)
d.to_csv(args.out/'july.tsv',sep='\t',index=False)
print('July rows',len(d),'max abs MC SE',d.difference_in_MC_SE.abs().max(),
      'discordant z',sum(d.discordant_z),'of which shaded',sum(d.discordant_z & (d.padj>=.05)))
