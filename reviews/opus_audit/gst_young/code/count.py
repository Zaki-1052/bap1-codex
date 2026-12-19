# research/reviews/opus_audit/gst_young/code/count.py
"""Count GST-MeCP2 CUT&RUN fragments of all 30 lab libraries on four region sets.

Region sets (autosomes only; the fragment HDF5 files hold autosomes only):
  adult : the 36,804 regions of the lab's adult 7 v 7 run (260806_MeCP2_adult_filtered_final, summits=FALSE)
  p13   : the 93,156 401 bp windows of the lab's P13 5 v 5 run (MeCP2_P13)
  p12   : the 164,974 401 bp windows of the lab's P12 2 v 2 run (MeCP2_P12_260528)
  union : the three sets merged (overlapping or touching intervals joined), with origin flags
DiffBind writes GRanges, 1-based closed; converted to 0-based half-open [start-1, end).

Fragments: proper autosomal pairs from /data2/codex/work/retained/noncg/fragments/<track>.h5
(start 0-based, length = template span). Counting: fragments overlapping the interval
(start < b and end > a), MAPQ >= 15, duplicates kept (DiffBind defaults mapQCth=15,
bRemoveDuplicates=FALSE). A q30u variant (MAPQ >= 30, exact-endpoint duplicates collapsed)
is written for sensitivity.

Also: per-library MAPQ>=30 fragment midpoints in the floxed Bap1 core and flanks
(settle_ctrl3 method; chr14 core 31254032-31256791, flanks 31243400-31253400 and 31257400-31267400).

Outputs: work/scratch/opus_audit/gst_young/counts_<set>_<filter>.parquet, results/regions_<set>.tsv.gz,
results/library_table.tsv, results/bap1_core.tsv
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
import bioframe as bf

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")
FRAG = Path("/data2/codex/work/retained/noncg/fragments")
LIBTAB = Path("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv")  # read-only input
DPA = Path("/data2/rs_256/workdir/DPA/MeCP2")
SETS = {
    "adult": DPA / "260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt",
    "p13": DPA / "MeCP2_P13/MeCP2_P13_diffbind_diffbind_results.txt",
    "p12": DPA / "MeCP2_P12_260528/MeCP2_P12_260528_diffbind_results.txt",
}
AUT = [f"chr{i}" for i in range(1, 20)]
CORE = (31254032, 31256791)
FLANKS = [(31243400, 31253400), (31257400, 31267400)]


def read_set(name, path):
    d = pd.read_csv(path, sep="\t")
    n0 = len(d)
    d = d[d.seqnames.isin(AUT)].copy()
    d["chrom"] = d.seqnames
    d["a"] = d.start.astype(np.int64) - 1
    d["b"] = d.end.astype(np.int64)
    assert (d.b - d.a == d.width).all(), name
    d = d.sort_values(["chrom", "a"]).reset_index(drop=True)
    d.insert(0, "rid", [f"{name}_{i}" for i in range(len(d))])
    print(name, "rows", n0, "autosomal", len(d), "FDR<0.05", int((d.FDR < 0.05).sum()), flush=True)
    return d[["rid", "chrom", "a", "b", "Conc", "Conc_mut", "Conc_ctrl", "Fold", "p.value", "FDR"]]


def union(sets):
    parts = []
    for k, d in sets.items():
        x = d[["chrom", "a", "b"]].rename(columns={"a": "start", "b": "end"}).copy()
        x["src"] = k
        parts.append(x)
    allr = pd.concat(parts, ignore_index=True)
    m = bf.merge(allr, min_dist=0)  # joins overlapping and book-ended intervals
    m = m.rename(columns={"start": "a", "end": "b"}).sort_values(["chrom", "a"]).reset_index(drop=True)
    m.insert(0, "rid", [f"union_{i}" for i in range(len(m))])
    for k, d in sets.items():
        ov = bf.overlap(m.rename(columns={"a": "start", "b": "end"})[["chrom", "start", "end", "rid"]],
                        d.rename(columns={"a": "start", "b": "end"})[["chrom", "start", "end", "rid", "FDR", "Fold"]],
                        how="inner", suffixes=("", "_s"))
        m[f"in_{k}"] = m.rid.isin(ov.rid)
        if k == "adult":
            sig = ov[ov.FDR_s < 0.05]
            m["adult_sig_up"] = m.rid.isin(sig[sig.Fold_s > 0].rid)
            m["adult_sig_down"] = m.rid.isin(sig[sig.Fold_s < 0].rid)
    return m[["rid", "chrom", "a", "b"] + [c for c in m.columns if c.startswith(("in_", "adult_sig"))]]


def load(h5path, chroms=AUT):
    out = {}
    with h5py.File(h5path, "r") as h:
        for c in chroms:
            g = h[c]
            s = g["start"][:].astype(np.int64)
            L = g["length"][:].astype(np.int64)
            q = g["mapq"][:]
            u = g["unique"][:]
            out[c] = (s, s + L, q, u)
    return out


def count(fr, regions, minq, uniq):
    res = np.zeros(len(regions), dtype=np.int64)
    for c, idx in regions.groupby("chrom").indices.items():
        s, e, q, u = fr[c]
        k = q >= minq
        if uniq:
            k &= u
        ss = np.sort(s[k]); ee = np.sort(e[k])
        a = regions.a.values[idx]; b = regions.b.values[idx]
        res[idx] = np.searchsorted(ss, b, side="left") - np.searchsorted(ee, a, side="right")
    return res


def main():
    t0 = time.time()
    sets = {k: read_set(k, p) for k, p in SETS.items()}
    sets["union"] = union({k: sets[k] for k in ("adult", "p13", "p12")})
    u = sets["union"]
    print("union", len(u), "in_adult", int(u.in_adult.sum()), "in_p13", int(u.in_p13.sum()), "in_p12", int(u.in_p12.sum()),
          "adult_sig_up", int(u.adult_sig_up.sum()), "adult_sig_down", int(u.adult_sig_down.sum()), flush=True)
    for k, d in sets.items():
        d.to_csv(RES / f"regions_{k}.tsv.gz", sep="\t", index=False)

    lib = pd.read_csv(LIBTAB, sep="\t", dtype={"batch": str})
    assert len(lib) == 30, len(lib)
    lib["h5"] = [str(FRAG / f"{t}.h5") for t in lib.track]
    mats = {(k, f): {} for k in sets for f in ("q15", "q30u")}
    core_rows = []
    extra = []
    for r in lib.itertuples():
        fr = load(r.h5)
        n_q15 = sum(int((v[2] >= 15).sum()) for v in fr.values())
        n_q30u = sum(int(((v[2] >= 30) & v[3]).sum()) for v in fr.values())
        n_all = sum(len(v[0]) for v in fr.values())
        extra.append(dict(track=r.track, aut_frag_all=n_all, aut_frag_q15=n_q15, aut_frag_q30u=n_q30u))
        for k, d in sets.items():
            for f, (q, uq) in {"q15": (15, False), "q30u": (30, True)}.items():
                mats[(k, f)][r.track] = count(fr, d, q, uq)
        s, e, q, _ = fr["chr14"]
        mid = (s + (e - s) // 2)[q >= 30]
        core_rows.append(dict(track=r.track, stage=r.stage, genotype=r.genotype, batch=r.batch,
                              core=int(((mid >= CORE[0]) & (mid < CORE[1])).sum()),
                              flank=int(sum(((mid >= a) & (mid < b)).sum() for a, b in FLANKS))))
        print(r.track, "q15 frags", n_q15, {k: int(mats[(k, 'q15')][r.track].sum()) for k in sets},
              f"{time.time() - t0:.0f}s", flush=True)
    for (k, f), m in mats.items():
        M = pd.DataFrame(m)
        M.insert(0, "rid", sets[k].rid.values)
        M.to_parquet(SCR / f"counts_{k}_{f}.parquet", index=False)
    lib = lib.merge(pd.DataFrame(extra), on="track")
    keep = ["track", "stage", "genotype", "batch", "replicate", "role", "bam", "h5", "diffbind_libsize",
            "aut_frag_all", "aut_frag_q15", "aut_frag_q30u"]
    lib[keep].to_csv(RES / "library_table.tsv", sep="\t", index=False)
    pd.DataFrame(core_rows).to_csv(RES / "bap1_core.tsv", sep="\t", index=False)
    print("done", f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
