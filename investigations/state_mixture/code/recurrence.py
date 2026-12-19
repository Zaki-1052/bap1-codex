# investigations/state_mixture/code/recurrence.py
"""Compare frequencies of repeated ATAC signs with fixed and chromosome-omitted populations."""
from common import *
from panels import eligible,read_panels
from effects import chromosome_jackknife,PERM,OBS
from scope import COMPARE


def frequencies(v,chrom,sign):
    keep = np.abs(v)>1.e-12
    chosen = ((sign*v>0)&keep).all(1)
    n = len(v)
    return n,int(chosen.sum()),np.array([chosen[chrom!=c].mean() for c in AUTO])


def relative(qa,qb):
    a,na,x = qa
    b,nb,y = qb
    assert min(na,nb,x.min(),y.min())>0
    d = na/a - nb/b
    ratio = (na/a)/(nb/b)
    logd = np.log(ratio)
    q = chromosome_jackknife(d,x-y)
    r = chromosome_jackknife(logd,np.log(x/y))
    return dict(n_a=a,n_b=b,count_a=na,count_b=nb,rate_a=na/a,rate_b=nb/b,gap=d,lo=q['chr_lo'],
               hi=q['chr_hi'],rate_ratio=ratio,ratio_lo=np.exp(r['chr_lo']),ratio_hi=np.exp(r['chr_hi']))


def run():
    x = positions()
    _,shared = eligible(x,'main')
    p = read_panels()
    counts = bulk_counts()
    y = counts/counts[shared].mean(0)
    answers = []
    old = readtab(OUT/'element_signs.tsv',dtype={'split':str})
    observed = np.flatnonzero((PERM==OBS).all(1)).item()
    for split in SPLITS:
        ids = p[(p['mode']=='main')&p.split.eq(split)].set_index('name').ordered_ids.to_dict()
        for a,b in COMPARE:
            for sign,name in [(1,'both_up'),(-1,'both_down')]:
                vals = []
                null = []
                for group in [a,b]:
                    i = ids[group]
                    diff = []
                    for t in [0,1]:
                        u = BATCH==t
                        diff.append(y[i][:,u]@(2.*PERM[:,u].T))
                    sample = np.stack([v[:,observed] for v in diff],axis=1)
                    obs = frequencies(sample,x.chrom.to_numpy()[i],sign)
                    vals.append(obs)
                    prior = old[(old.split==split)&old.required.eq(0)&old.group.eq(group)]
                    assert prior[name].item()==obs[1]
                    null.append(((sign*diff[0]>1.e-12)&(sign*diff[1]>1.e-12)).mean(0))
                stats=relative(*vals)
                dist=null[0]-null[1]
                np.testing.assert_allclose(dist[observed],stats['gap'],atol=1.e-12)
                answers.append(dict(split=split,group=a,comparison=b,direction=name,**stats,
                              permutations=(np.abs(dist)>=abs(stats['gap'])-1.e-10).sum()))
    result=pd.DataFrame(answers)
    write(result,'recurrence.tsv')
    print(result.query("split=='11'").round(4).to_string(index=False))


if __name__=='__main__':
    run()
