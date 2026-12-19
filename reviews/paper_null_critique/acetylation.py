# reviews/paper_null_critique/acetylation.py
"""Check whether a nearly closed list gives exactly the reported site counts."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import bioframe as bf

out=Path(__file__).resolve().parent
audit=out.parent/'audit_contacts'
sys.path.insert(0,str(audit))
from overlap import (bed, dirs, f1, hit, keyset, load, manifest, mask, merged,
                     placements, source, within, workdir)
from prefixes import prefix_probs
print('Python',sys.version,'pandas',pd.__version__,'numpy',np.__version__,'bioframe',bf.__version__)
for f in ('overlap.py','prefixes.py'):
    source(audit/f)

# Current staging uses the original, uncapped consensus as its label population.
# The down-labeled H3K27ac parents happen to be a full coordinate subset.
base = workdir/'Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA/fullpeak_summits'
x=bed(base/'adult_H3K27ac_fullpeak_down.bed')
su=bed(base/'adult_H3K27ac_summit_down.bed')
u=load('1C','K27ac_consensus')
assert len(x)==len(su) and len(keyset(x))==len(x)
center=np.where((x.chrom==su.chrom)&(su.start>=x.start)&(su.end<=x.end),
                (su.start+su.end)//2,(x.start+x.end)//2)
broad=x.end-x.start>10000
cap=x.copy()
cap.loc[broad,'start']=center[broad]-5000
cap.loc[broad,'end']=center[broad]+5000
eligible=~hit(cap,mask)
a=cap[eligible]
b=x[eligible]
assert keyset(a)==keyset(load('1C','K27ac_down')) and len(a)==6586
assert keyset(b)<=keyset(u) and len(keyset(b))==len(a)
saved=pd.read_csv(source(f1/'F1C_overlap_enrichment.csv'))
rows=[]
for r in saved.loc[saved['query']=='K27ac_down'].itertuples():
    targ=load('1C',r.target)
    ya,yb=hit(a,targ),hit(b,targ)
    assert sum(ya)==r.observed
    rows.append(dict(query='K27ac_down',target=r.target,n_query=len(a),universe=len(u),
                     target_in_universe=sum(hit(u,targ)),staged_count=sum(ya),parent_count=sum(yb),
                     became_hit=sum(ya&~yb),ceased_hit=sum(~ya&yb)))
p=pd.DataFrame(rows)
assert len(p)==6
print(p.to_string(index=False))
p.to_csv(out/'acetylation_parents.tsv',sep='\t',index=False)

# The narrative uses both a mark-specific footprint and a pooled footprint.
# For one illustrative 2E cell, hold the query intersection and target fixed.
footprints=['K27ac_consensus','K27me3_consensus','K119ub_consensus','ATAC_consensus']
pooled=merged(pd.concat([load('2E',m) for m in footprints],ignore_index=True))
acet=merged(load('2E','K27ac_consensus'))
other=merged(pd.concat([load('2E',m) for m in footprints[1:]],ignore_index=True))
acet_exclusive=bf.subtract(acet,other)
def length(frame):
    return int((frame.end-frame.start).sum())
shared=length(acet)-length(acet_exclusive)
assert length(acet)+length(other)-shared==length(pooled)
print('H3K27ac footprint',length(acet),'bp includes',shared,'bp shared with one or more of the other three assays.')
inventory=[]
for name in footprints+['K27ac_up','loops_up']:
    raw=bed(dirs['2E']/(name+'.bed'))
    valid=load('2E',name)
    space=merged(valid)
    inventory.append(dict(source=name,autosomal_unmasked=len(raw),after_mask=len(valid),
                          disjoint_components=len(space),bp=length(space)))
inv=pd.DataFrame(inventory)
print(inv.to_string(index=False))
inv.to_csv(out/'acetylation_counts.tsv',sep='\t',index=False)
x=load('2E','K27ac_up')
target=load('2E','loops_up')
contained=within(x,acet)
assert all(within(x[contained].reset_index(drop=True),pooled))
all_rows=x.assign(width=x.end-x.start,inside_pooled=within(x,pooled),inside_K27ac=contained,
                  hits_other_assay=hit(x,other),hits_loops_up=hit(x,target))
assert not all_rows.duplicated(['chrom','start','end']).any()
all_rows.to_csv(out/'acetylation_queries.tsv.gz',index=False,sep='\t',compression={'method':'gzip','mtime':0})
sub=all_rows[contained].copy()
w=(sub.end-sub.start).to_numpy()
n_hit=sum(hit(sub,target))
print('K27ac_up x loops_up, fixed subset in K27ac footprint',n_hit,'of',len(w))
print('Width range',min(w),max(w),'bp, median',np.median(w),'bp.')
def opportunities(pool,width):
    starts=placements(pool,width)
    assert np.min(starts)>0
    gaps=bf.subtract(pool,merged(target))
    hits=starts-placements(gaps,width)
    assert (hits>=0).all() and (hits<=starts).all()
    return hits,starts
results=[]
for key,space in [('pooled',pooled),('K27ac',acet)]:
    h,n=opportunities(space,w)
    legal=sum(1-(n-h)/n)
    sub[key+'_hits']=h
    sub[key+'_starts']=n
    sub[key+'_chr_hits']=-1
    sub[key+'_chr_starts']=-1
    by_chrom=0.
    for c,part in sub.groupby('chrom'):
        hc,nc=opportunities(space[space.chrom==c],(part.end-part.start).to_numpy())
        sub.loc[part.index,key+'_chr_hits']=hc
        sub.loc[part.index,key+'_chr_starts']=nc
        by_chrom+=sum(1-(nc-hc)/nc)
    assert abs((sub[key+'_chr_hits']/sub[key+'_chr_starts']).sum()-by_chrom)<1e-8
    print(key,'legal',legal,'legal within chromosome',by_chrom)
    results.append(dict(query='K27ac_up',target='loops_up',pool=key,supported_n=len(w),supported_hits=n_hit,
                        legal_mean=legal,legal_chrom_mean=by_chrom,legal_log2_OE=np.log2(n_hit/legal),
                        legal_chrom_log2_OE=np.log2(n_hit/by_chrom)))
sub.to_csv(out/'acetylation_opportunities.tsv.gz',index=False,sep='\t',compression={'method':'gzip','mtime':0})
pd.DataFrame(results).to_csv(out/'acetylation_space.tsv',sep='\t',index=False)
print('prefix mean under old placement on the same subset',sum(prefix_probs(pooled,target,w)))
pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'acetylation_inputs.tsv',sep='\t',index=False)
