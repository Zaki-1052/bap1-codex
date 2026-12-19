# reviews/paper_null_critique/conditional.py
"""Test how target, support and sampling choices affect the staged overlaps."""
import sys
from pathlib import Path
import os
import pandas as pd
import numpy as np
import bioframe as bf

out = Path(__file__).resolve().parent
audit = out.parent/'audit_contacts'
sys.path.insert(0, str(audit))
from overlap import (bed, chroms, cols, dirs, f1, f2, hit, keyset, load, manifest,
                     mask, merged, placements, source, within, workdir)
from prefixes import prefix_probs

print('Python',sys.version, 'pandas',pd.__version__,'numpy',np.__version__, 'bioframe',bf.__version__)
for f in ('overlap.py','prefixes.py'):
    source(audit/f)
panel = pd.concat([pd.read_csv(source(d/f'F{n}_overlap_enrichment.csv')).assign(panel=n)
                   for d,n in [(f1,'1C'), (f2,'2E')]])
assert len(panel)==110 and not panel.duplicated(['query','target']).any()
new = pd.read_table(source(audit/'replacement/estimates.tsv'))
ref = pd.read_table(source(audit/'checks/spatial.tsv'))
rows = panel.set_index(['query','target'])
repl = new.set_index(['query','target'])
prior = ref.set_index(['query','target'])

marks={'ATAC':'ATAC','K119ub':'H2AK119ub','K27ac':'H3K27ac','K27me3':'H3K27me3'}
criteria=[]
# Exact parent coordinates on the historical BED arithmetic, before and after capping.
for mark,full in marks.items():
    filename = 'ATAC_allATAC' if mark=='ATAC' else mark
    base = Path(os.environ['REPOS'])/'mariner_hi-c/peaks/diffbind'
    raw = pd.read_table(source(base/(filename+'_diffbind_results_summit_appended_ap.txt')))
    raw = raw.loc[raw.Peak_Chr.isin(chroms)].rename(columns=dict(Peak_Chr='chrom',Peak_Start='start',Peak_End='end')).reset_index(drop=True)
    full_clean=raw[~hit(raw,mask)]
    univ=load('1C',mark+'_consensus')
    assert len(univ)==len(keyset(univ))
    print(mark,'masked uncapped tested vs consensus',len(full_clean),len(univ),'exact',len(keyset(full_clean)&keyset(univ)))
    for s in ['up','down']:
        q=mark+'_'+s
        stem = workdir/'Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA/fullpeak_summits'
        path=stem/f'adult_{full}_fullpeak_{s}.bed'
        x=bed(path)
        su=bed(stem/f'adult_{full}_summit_{s}.bed')
        assert len(x)==len(su) and len(keyset(x))==len(x)
        use=((x.chrom==su.chrom)&(su.start>=x.start)&(su.end<=x.end))
        center=np.where(use,(su.start+su.end)//2,(x.start+x.end)//2)
        covered=x.end-x.start>10000
        capped=x.copy()
        capped.loc[covered,'start']=center[covered]-5000
        capped.loc[covered,'end']=center[covered]+5000
        eligible=~hit(capped,mask)
        sel=capped[eligible]
        assert len(sel)==len(load('1C',q)) and keyset(sel)==keyset(load('1C',q))
        original=x[eligible]
        assert keyset(original)<=keyset(raw)
        criteria.append(dict(query=q,staged_n=len(sel),capped_n=int(sum(covered&eligible)),
                            original_exact=len(keyset(original)&keyset(univ)),staged_exact=len(keyset(sel)&keyset(univ)),
                            staged_any_overlap=sum(hit(sel,univ)),consensus_n=len(univ),tested_uncapped_n=len(full_clean),
                            tested_uncapped_in_consensus=len(keyset(full_clean)&keyset(univ))))
df=pd.DataFrame(criteria)
df.to_csv(out/'members.tsv',sep='\t',index=False)
print(df.to_string(index=False))

# If the intended unit were a merged genomic locus, hold the merged universe fixed
# and label that locus once when it contains one or more class-specific anchors.
def calc_odds(a,b,c,d):
    return np.log2(((a+.5)*(d+.5))/((b+.5)*(c+.5)))
u=load('compartment','loops_all')
parent=[]
for group in ['loops_up','loops_down','loops_invariant']:
    x=load('compartment',group)
    q=hit(u,x)
    for name in ['A_cmpt','B_cmpt','PC1_up','PC1_down']:
        y=load('compartment',name)
        t=hit(u,y)
        a,b,c,d=map(int,[sum(q&t),sum(q&~t),sum(~q&t),sum(~q&~t)])
        old=rows.loc[group,name]
        assert old.n_query==len(x) and old.observed==sum(hit(x,y))
        parent.append(dict(query=group,target=name,old_n=len(x),old_hits=old.observed,old_log2_OR=old.log2OR,
                           projected_n=a+b,projected_hits=a,comparison_n=c+d,comparison_hits=c,
                           projected_log2_OR=calc_odds(a,b,c,d),revised_log2_OR=repl.loc[group,name].log2OR))
pr=pd.DataFrame(parent)
pr.to_csv(out/'parent_labels.tsv',sep='\t',index=False)
print(pr.round(4).to_string(index=False))

# Calculate the expected hit count under the prefix approximation on identical
# supported queries. Compare pooled legal starts with original-chromosome starts.
pool=merged(pd.concat([load('2E',m+'_consensus') for m in marks],ignore_index=True))
def bp(d):
    return int((d.end-d.start).sum())
assert len(pool)==76172 and bp(pool)==181479731
print('Pooled base count',bp(pool),'prefix-end sum',pool.end.sum())
def restrict(a,b):
    d=bf.overlap(merged(a),b,how='inner',return_overlap=True)
    return merged(d.assign(start=d.overlap_start,end=d.overlap_end))
def legal(space,gaps,w):
    n=placements(space,w)
    assert (n>0).all()
    return 1-placements(gaps,w)/n
trials=[]
for target in ['loops_up','loops_down','loops_invariant']:
    y=load('2E',target)
    bt=restrict(y,pool)
    gaps=bf.subtract(pool,merged(y))
    assert bp(gaps)+bp(bt)==bp(pool)
    for query in df['query']:
        old=rows.loc[query,target]
        curr=repl.loc[query,target]
        sp=prior.loc[query,target]
        x=load('2E',query)
        contained=within(x,pool)
        w=(x.end-x.start).to_numpy()
        hits=hit(x,y)
        wsub=w[contained]
        # The base-pair OR is calculated without any randomization.
        bx=restrict(x,pool)
        a=bp(restrict(bx,bt))
        b,c=bp(bx)-a,bp(bt)-a
        d=bp(pool)-a-b-c
        assert min(a,b,c,d)>0 and abs(calc_odds(a,b,c,d)-old.log2OR)<1e-10
        win=legal(pool,gaps,wsub).sum()
        pre=prefix_probs(pool,y,w)
        home=0.
        for chrom,z in x[contained].groupby('chrom'):
            home+=legal(pool[pool.chrom==chrom],gaps[gaps.chrom==chrom],(z.end-z.start).to_numpy()).sum()
        support_hits=hits[contained].sum()
        assert old.observed==sum(hits) and old.n_query==len(x)
        assert abs(win-sp.expected)<1e-7 and support_hits==sp.hits and len(wsub)==sp.n
        trials.append(dict(query=query,target=target,bp_in_query_target=a,bp_query_only=b,bp_target_only=c,bp_neither=d,
                           color_log2_OR=old.log2OR,z=old.z,archived_n=len(x),archived_hits=old.observed,
                           archived_mean=sp.archived_mean,all_prefix_mean=pre.sum(),supported_n=len(wsub),supported_hits=support_hits,
                           supported_prefix_mean=pre[contained].sum(),legal_pooled_mean=win,legal_chrom_mean=home,
                           legal_pooled_log2_OE=np.log2(support_hits/win),legal_chrom_log2_OE=np.log2(support_hits/home),
                           assay_log2_OR=curr.log2OR))
t=pd.DataFrame(trials)
assert len(t)==24
t.to_csv(out/'same_support.tsv',sep='\t',index=False)
v=t[['color_log2_OR','z','legal_pooled_log2_OE','legal_chrom_log2_OE','assay_log2_OR']].copy()
v['supported_prefix']=t.supported_hits-t.supported_prefix_mean
sgn=np.sign(v)
assert (sgn!=0).all().all()
print(t.round(3).to_string(index=False))
print('Sign differences')
print(pd.DataFrame({k:sgn.ne(x,axis=0).sum() for k,x in sgn.items()}))
print('Shared disagreements (color vs z) and (color vs assay)')
print(t[(sgn.color_log2_OR!=sgn.z)&(sgn.color_log2_OR!=sgn.assay_log2_OR)][['query','target']])
print('Changed signs matching on chromosome and width')
print(new.loc[np.sign(new.log2OR)!=np.sign(new.matched_log2_ratio),['query','target','log2OR','matched_log2_ratio','matched_lo','matched_hi']])
pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'inputs.tsv',sep='\t',index=False)
