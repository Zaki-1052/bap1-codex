# reviews/final/histone/verify_placement.py
"""Independent sampler for uniform legal interval starts, used to check expected overlap pair counts."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"histone_overlap"))
import source_check as src

# Distinct offsets allow vectorized interval counting without a chromosome loop.
OFFSET = {c:10**9*i for i,c in enumerate(src.AUTO)}


def encode(bed):
    code = bed.chrom.map(OFFSET).to_numpy(np.int64)
    left = code+bed.start.to_numpy(np.int64)
    right = code+bed.end.to_numpy(np.int64)
    assert ((right-left)>0).all() and np.all(bed.end<10**9)
    return left,right


def prepare(u,width):
    left,right = encode(u)
    j = np.argsort(left)
    assert (left[j[1:]]>right[j[:-1]]).all()
    p = np.argsort(left-right,kind="stable")
    left,right = left[p],right[p]
    length = right-left
    acc = np.r_[0,np.cumsum(length,dtype=np.int64)]
    number = np.searchsorted(-length,-width,side="right")
    assert number.min()>=1
    total = acc[number]-(width-1)*number
    return left,right,acc,number,total


def draw(width,params,rng,repeats,ranks=None):
    """Pick ranks among all legal starts and binary search for the containing segment.

    width is one integer length per query. Coordinates returned have chromosome
    offsets added. Sample placements can overlap each other. Regions never straddle
    gaps. Ranks are zero based.
    """
    left,right,acc,number,total = params
    if ranks is None:
        ranks = rng.integers(low=0,high=total,size=(repeats,len(width)),dtype=np.int64)
    assert (ranks>=0).all() and np.all(ranks<total)
    lo = np.zeros_like(ranks)
    hi = np.broadcast_to(number,ranks.shape).copy()
    while np.any(hi>lo+1):
        mid = (lo+hi)//2
        use = acc[mid]-(width-1)*mid <= ranks
        lo = np.where(use,mid,lo)
        hi = np.where(use,hi,mid)
    start = left[lo]+ranks-(acc[lo]-(width-1)*lo)
    end = start+width
    assert (start>=left[lo]).all() and (end<=right[lo]).all()
    return start,end


def test():
    space = pd.DataFrame([["chr1",5,7],["chr1",12,19],["chr3",16,27],["chr2",2,4]],columns=src.POS)
    for k in range(1,12):
        expect = sorted(a+OFFSET[c] for c,l,r in space.itertuples(index=False,name=None) for a in range(l,r-k+1))
        widths = np.full(len(expect),k)
        params = prepare(space,widths)
        assert np.all(params[-1]==len(expect))
        a,b = draw(widths,params,None,1,np.arange(len(expect))[None,:])
        np.testing.assert_array_equal(np.sort(a[0]),expect)
        np.testing.assert_array_equal(b-a,widths[None,:])


def main():
    test()
    rng = np.random.default_rng(11472)
    print("Exhaustive rank check passed. Seed 11472, independent placements, 512 replicates.")
    archive = pd.read_table(HERE/"pair_expectations.tsv")
    tasks = {"S1G_candidate":["Dev_up","Dev_dn","GenoLate_up","GenoLate_dn"],
             "H2AZ":["glH2Az_up","glH2Az_dn","glH2Azub_up","glH2Azac_up"]}
    out,replicates = [],[]
    for study,names in tasks.items():
        base = src.AGE if study=="S1G_candidate" else src.RUN/"260818_H2Az_crosswise"
        folder = base/"beds" if study=="S1G_candidate" else base/"beds/fullpeak"
        def load(path):
            return src.clean(src.intervals(path))
        for name in names:
            group = name.split("_")[0]
            space = src.union(load(base/"universes"/("U_"+group+".bed")))
            q = load(folder/(name+".bed"))
            w = (q.end-q.start).to_numpy(np.int64)
            params = prepare(space,w)
            target = ("GenoLate" if group=="Dev" else "Dev") if study=="S1G_candidate" else "glK119ub"
            tnames = [target+"_up",target+"_dn"]
            targets = []
            for n in tnames:
                a,b = encode(load(folder/(n+".bed")))
                targets.append((np.sort(a),np.sort(b)))
            values = []
            for _ in range(32):
                a,b = draw(w,params,rng,16)
                values.append(np.stack([(np.searchsorted(l,b)-np.searchsorted(r,a,side="right")).sum(axis=1)
                                        for l,r in targets],axis=1))
            counts = np.vstack(values)
            assert counts.shape==(512,2)
            for i,n in enumerate(tnames):
                v = archive[(archive.study==study)&(archive.geometry=="fullpeak")&
                            (archive["query"]==name)&(archive.target==n)]
                assert len(v)==1 and len(q)==v.n.item()==v.archived_n.item()
                expected = v.legal_expected.item()
                y = counts[:,i]
                mean = y.mean()
                sd = y.std(ddof=1)
                assert sd>0
                z = (mean-expected)*np.sqrt(len(y))/sd
                out.append(dict(study=study,query=name,target=n,n=len(q),pairs=v.pairs.item(),prediction=expected,
                                mean=mean,sd=sd,mc_SE_units=z,low=np.quantile(y,.025),high=np.quantile(y,.975)))
                replicates.append(pd.DataFrame(dict(study=study,query=name,target=n,trial=np.arange(1,len(y)+1),pairs=y)))
            print(study,name,"checked",len(q)*len(counts),"placements",flush=True)
    result = pd.DataFrame(out)
    print(result.round(4).to_string(index=False))
    assert result.mc_SE_units.abs().max()<5
    result.to_csv(HERE/"simulated.tsv",sep="\t",index=False)
    pd.concat(replicates).to_csv(HERE/"draws.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    print("PASS")


if __name__=="__main__":
    main()
