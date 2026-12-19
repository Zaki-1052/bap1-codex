# reviews/final/histone/placement.py
"""Repair the expected number of overlapping pairs for region-placement studies.

Each query width is kept. Each fully contained integer start among the
reduced allowed regions has equal probability. Each target interval counts
separately, as in numOverlaps(count.once=FALSE).
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import bioframe as bf

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"histone_overlap"))
import source_check as src
COL = ["chrom","start","end"]


def starts(lengths, w):
    """Number of ways to place each width over all segments in lengths."""
    z = np.sort(np.asarray(lengths,dtype=np.int64))
    assert z.size==0 or z[0]>=0
    tail = np.r_[np.cumsum(z[::-1],dtype=np.int64)[::-1],0]
    i = np.searchsorted(z,w)
    return tail[i] - (len(z)-i)*(w-1)


def pair_mass(space,targets,w):
    """Count (allowed integer start, overlapping target) pairs for each width.

    For each target intersecting a contiguous allowed segment, remove all
    positions that fit wholly before or wholly after that target. Add the
    remaining positions, including multiplicity across targets.
    """
    h = bf.overlap(space,targets,how="inner",return_overlap=True)
    n = starts(h.end-h.start,w)-starts(h.overlap_start-h.start,w)-starts(h.end-h.overlap_end,w)
    assert np.all(n>=0)
    return n


def contained(q,space):
    # space is disjoint and merged, so at most one intersection can cover q.
    j = bf.overlap(q,space,how="inner",return_index=True)
    pick = j.loc[(j.start>=j.start_)&(j.end<=j.end_), "index"]
    assert pick.is_unique
    return q.index.isin(pick)


def test():
    # Includes overlapping targets, duplicated intervals, adjacent bases,
    # a target spanning more than one segment, and a contig with no target.
    rng = np.random.default_rng(6136)
    u = pd.DataFrame([["chr1",1,14],["chr1",16,25],["chr2",3,18],["chr4",18,22]],columns=COL)
    for k in range(12):
        pos = rng.integers(0,26,8)
        intervals = [("chr1",10,17),("chr1",10,17),("chr2",17,21)]
        intervals.extend((f"chr{1+i%3}",int(p),int(p+1+i)) for i,p in enumerate(pos))
        b = pd.DataFrame(intervals,columns=COL)
        w = np.arange(1,16)
        direct_n = []
        direct_hit = []
        for size in w:
            t = [(c,i,i+size) for c,s,e in u.itertuples(index=False,name=None)
                 for i in range(s,e-size+1)]
            direct_n.append(len(t))
            direct_hit.append(sum(c==d and i<v and j>l for c,i,j in t for d,l,v in intervals))
        np.testing.assert_array_equal(starts(u.end-u.start,w),direct_n)
        np.testing.assert_array_equal(pair_mass(u,b,w),direct_hit)
        expected = [any(c==d and i>=l and j<=v for d,l,v in u.itertuples(index=False,name=None))
                    for c,i,j in intervals]
        np.testing.assert_array_equal(contained(b,u),expected)
    src.test_sampler()
    print("Direct enumeration passed for 180 width and target combinations, plus containment and prefix check.")


def measure(tag,folder,mode,bed_folder,result_folder):
    file, = result_folder.glob("*combined.csv")
    original = pd.read_csv(src.source(file))
    assert not original.duplicated(["QuerySet","TargetSet"]).any()
    qsets = original.QuerySet.unique()
    assert set(qsets)==set(original.TargetSet) and len(qsets)**2==len(original)
    frames = {i:src.clean(src.intervals(bed_folder/(i+".bed"))) for i in qsets}
    groups = sorted({k.rsplit("_",1)[0] for k in qsets})
    rows = []
    for key in groups:
        u = src.union(src.clean(src.intervals(folder/"universes"/("U_"+key+".bed"))))
        assert not u.duplicated().any()
        chosen = [z for z in qsets if z.startswith(key+"_")]
        assert len(chosen)==2
        allowed = {name:contained(frames[name],u) for name in chosen}
        for ref,b in frames.items():
            sets = original[original.TargetSet==ref].set_index("QuerySet")
            for name in chosen:
                v = sets.loc[name]
                a = frames[name]
                w = (a.end-a.start).to_numpy(np.int64)
                ok = allowed[name]
                obs = src.counts(a,b)
                assert len(a)==v.n_query and obs.sum()==v.observed
                prefix = src.empirical_mean(u,b,w,False).sum()
                widths,multiplicity = np.unique(w[ok],return_counts=True)
                d = starts(u.end-u.start,widths)
                assert ok.sum()>0 and (d>0).all()
                expected = np.sum(multiplicity*pair_mass(u,b,widths)/d)
                count = obs[ok].sum()
                # Compare on identical supported queries as well as in the archive.
                wrong = src.empirical_mean(u,b,w[ok],False).sum()
                assert np.isfinite(expected) and (expected>0 or count==0)
                rows.append(dict(study=tag,geometry=mode,query=name,target=ref,
                     different_group=key!=ref.rsplit("_",1)[0],archived_n=len(a),
                     archived_hits=int(v.observed),archived_mean=v.null_mean,archived_sd=v.null_sd,
                     archived_z=v.z,archived_log2OR=v.log2OR,duplicate_prefix_mean=prefix,
                     error_in_SE=(prefix-v.null_mean)/max(.0005,v.null_sd/100),
                     n=int(ok.sum()),hit_peaks=np.sum(obs[ok]>0),pairs=count,
                     prefix_expected=wrong,legal_expected=expected,
                     reverses=(count-wrong)*(count-expected)<0,
                     informative=(count>=10 and expected>=10 and wrong>=10)))
        print(tag,mode,key,len(u),[(z,len(frames[z]),int(allowed[z].sum())) for z in chosen],flush=True)
    return rows


def main():
    print(sys.version,np.__version__,pd.__version__,bf.__version__)
    test()
    src.source(Path(src.__file__))
    staged = src.RUN/"260818_H2Az_crosswise"
    for file in ["README.md","run_h2az_spatial.R","build_beds.sh","MANIFEST.tsv","run_all.log"]:
        src.source(staged/file)
    src.source(src.AGE/"run_h2aub_spatial.R")
    rows = measure("S1G_candidate",src.AGE,"fullpeak",src.AGE/"beds",src.AGE/"spatial")
    for mode in ["summit","fullpeak"]:
        rows.extend(measure("H2AZ",staged,mode,staged/"beds"/mode,staged/(mode+"_spatial")))
    r = pd.DataFrame(rows)
    assert len(r)==836 and np.isfinite(r.select_dtypes(include="number")).all().all()
    print(r.groupby(["study","geometry"]).error_in_SE.agg(["min","median","max","std","size"]))
    print("Same direction, broad H2AK119ub:")
    print(r[r.study.eq("S1G_candidate")&r["query"].str.startswith("Dev_")&r.target.str.startswith("GenoLate")].to_string(index=False))
    q = r[r.different_group & r.informative]
    print(q.groupby(["study","geometry"]).reverses.agg(["size","sum"]))
    print("Affected directional comparisons, with three counts >=10")
    print(q[q.reverses].head(12).to_string(index=False))
    r.to_csv(HERE/"pair_expectations.tsv",sep="\t",index=False)
    src.manifest(HERE/"pair_sources.tsv")
    print("PASS")


if __name__=="__main__":
    main()
