# research/reviews/opus_audit/upstream/code/consensus_provenance.py
"""Audit check (upstream unit, item 3): which per-library peak calls make up the lab's control
consensus peak sets in Func_annotation_v2/subtracted_bedfiles/consensus/Epi/ (used by Opus O1-O5
to define chromatin classes), and by what rule?

No generating script was found on EC2 (searched /data2/rs_256, /data/rs_256, /media/rs_256,
/home/ubuntu, repos/). This script reverse-engineers the rule from the individual blacklist-
subtracted SEACR / MACS2 calls in subtracted_bedfiles/:
  * support: for each consensus interval, how many control (and mutant) library peak sets overlap it
  * coverage: fraction of consensus bp covered by the union of control library peaks
  * candidate rules on control libraries only, compared by bp Jaccard and exact-interval matches:
      R_merge_k : merge all control peaks; keep merged intervals overlapped by >= k libraries
      R_multi_k : bp covered by >= k libraries (bedtools multiinter style), merged
Outputs: results/consensus_provenance_summary.tsv, results/consensus_support_<mark>.tsv.gz
"""
import re
import sys
from pathlib import Path

import bioframe as bf
import numpy as np
import pandas as pd

D = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles")
EPI = D / "consensus" / "Epi"
OUT = Path(__file__).resolve().parents[1] / "results"
CHROMS = [f"chr{i}" for i in range(1, 20)] + ["chrX"]

# Adult per-library calls. Late/adult Bap1 Math1 experiments only (P12 'early' and normal-development
# libraries excluded). Patterns are matched against file names in subtracted_bedfiles/.
MARKS = {
    "K27me3": dict(consensus="K27me3_ctrl.bed", mut_consensus="K27me3_mut.bed", pat=r"H3K27me3"),
    "K27ac": dict(consensus="K27ac_ctrl.bed", mut_consensus="K27ac_mut.bed", pat=r"H3K27ac"),
    "K4me3": dict(consensus="K4me3_ctrl.bed", mut_consensus="K4me3_mut.bed", pat=r"H3K4me3"),
    "K119ub": dict(consensus="K119ub_ctrl.bed", mut_consensus="K119ub_mut.bed", pat=r"H2AK119ub"),
    "ATAC": dict(consensus="ATAC_ctrl.bed", mut_consensus="ATAC_mut.bed", pat=r"ATAC"),
}


def read(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                     dtype={0: str}, comment="#")
    return df[df.chrom.isin(CHROMS)].reset_index(drop=True)


def files(pat):
    out = []
    for f in sorted(D.glob("*.bed")):
        n = f.name
        if n.startswith("._") or not re.search(pat, n):
            continue
        if re.search(r"P12|early|230815", n, re.I):
            continue
        if f.stat().st_size == 0:
            continue
        g = "mut" if re.search(r"mut", n, re.I) else ("ctrl" if re.search(r"ctr", n, re.I) else "other")
        out.append((n, g))
    return out


def bp(df):
    m = bf.merge(df) if len(df) else df
    return int((m.end - m.start).sum())


def jaccard(a, b):
    a, b = bf.merge(a), bf.merge(b)
    inter = bf.overlap(a, b, how="inner", return_overlap=True)
    i = int((inter.overlap_end - inter.overlap_start).sum()) if len(inter) else 0
    return i / (bp(a) + bp(b) - i), i / bp(b), i / bp(a)


def exact(a, b, tol=1):
    m = a.merge(b, on="chrom", suffixes=("_a", "_b"))
    return None if len(m) == 0 else None


def n_exact(a, b, tol):
    """number of intervals of b with an interval in a whose start and end are both within tol bp"""
    hits = 0
    for c in CHROMS:
        x = a[a.chrom == c]
        y = b[b.chrom == c]
        if not len(x) or not len(y):
            continue
        xs = np.sort(x.start.to_numpy())
        ix = np.argsort(x.start.to_numpy())
        xe = x.end.to_numpy()[ix]
        for s, e in zip(y.start.to_numpy(), y.end.to_numpy()):
            lo = np.searchsorted(xs, s - tol)
            hi = np.searchsorted(xs, s + tol, side="right")
            if hi > lo and np.any(np.abs(xe[lo:hi] - e) <= tol):
                hits += 1
    return hits


def rule_merge_k(libs, k):
    allp = pd.concat([d.assign(lib=i) for i, d in enumerate(libs)], ignore_index=True)
    m = bf.cluster(allp)
    nlib = m.groupby("cluster").lib.nunique()
    keep = nlib[nlib >= k].index
    cl = m[m.cluster.isin(keep)].groupby("cluster").agg(chrom=("chrom", "first"), start=("cluster_start", "first"),
                                                         end=("cluster_end", "first")).reset_index(drop=True)
    return cl.sort_values(["chrom", "start"]).reset_index(drop=True)


def rule_multi_k(libs, k):
    ev = []
    for d in libs:
        mm = bf.merge(d)
        ev.append(pd.DataFrame({"chrom": mm.chrom, "pos": mm.start, "d": 1}))
        ev.append(pd.DataFrame({"chrom": mm.chrom, "pos": mm.end, "d": -1}))
    ev = pd.concat(ev).groupby(["chrom", "pos"]).d.sum().reset_index().sort_values(["chrom", "pos"])
    rows = []
    for c, g in ev.groupby("chrom"):
        depth = np.cumsum(g.d.to_numpy())
        pos = g.pos.to_numpy()
        ok = depth >= k
        for i in np.nonzero(ok[:-1])[0]:
            rows.append((c, pos[i], pos[i + 1]))
    out = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    return bf.merge(out)[["chrom", "start", "end"]] if len(out) else out


def main():
    summ = []
    for mark, spec in MARKS.items():
        cons = read(EPI / spec["consensus"])
        consm = read(EPI / spec["mut_consensus"])
        fl = files(spec["pat"])
        ctrl = [(n, read(D / n)) for n, g in fl if g == "ctrl"]
        mut = [(n, read(D / n)) for n, g in fl if g == "mut"]
        other = [n for n, g in fl if g == "other"]
        print(f"\n=== {mark}: consensus ctrl {len(cons)} intervals {bp(cons)} bp; ctrl libs {len(ctrl)}; mut libs {len(mut)};"
              f" unassigned {other}", flush=True)
        for n, d in ctrl + mut:
            print("   ", n, len(d))
        # support per consensus interval
        sup = cons.copy()
        for tag, libs in [("ctrl", ctrl), ("mut", mut)]:
            cnt = np.zeros(len(cons), int)
            for n, d in libs:
                o = bf.overlap(cons, d, how="left", return_index=True, suffixes=("", "_l"))
                hit = o.dropna(subset=["index_l"])["index"].unique()
                cnt[hit] += 1
            sup[f"n_{tag}_libs"] = cnt
        sup.to_csv(OUT / f"consensus_support_{mark}.tsv.gz", sep="\t", index=False)
        uc = pd.concat([d for _, d in ctrl])
        um = pd.concat([d for _, d in mut]) if mut else uc.iloc[:0]
        cov_c = jaccard(uc, cons)[1]
        cov_m_only = None
        if len(um):
            o = bf.subtract(bf.merge(cons), bf.merge(uc))
            notc = bp(o) if len(o) else 0
            om = bf.overlap(o, bf.merge(um), how="inner", return_overlap=True) if notc else pd.DataFrame()
            cov_m_only = (int((om.overlap_end - om.overlap_start).sum()) if len(om) else 0) / bp(cons)
        row = {"mark": mark, "consensus_file": str(EPI / spec["consensus"]), "n_intervals": len(cons), "bp": bp(cons),
               "n_ctrl_libs": len(ctrl), "n_mut_libs": len(mut),
               "ctrl_libs": ";".join(n for n, _ in ctrl), "mut_libs": ";".join(n for n, _ in mut),
               "frac_cons_bp_covered_by_ctrl_union": cov_c,
               "frac_cons_bp_only_in_mut_peaks": cov_m_only,
               "support_ctrl_min": int(sup.n_ctrl_libs.min()), "support_ctrl_median": float(sup.n_ctrl_libs.median()),
               "frac_intervals_ctrl_support_0": float((sup.n_ctrl_libs == 0).mean()),
               "frac_intervals_ctrl_support_1": float((sup.n_ctrl_libs == 1).mean()),
               "frac_intervals_ctrl_support_ge2": float((sup.n_ctrl_libs >= 2).mean()),
               "mut_consensus_jaccard_vs_ctrl": jaccard(consm, cons)[0]}
        libs = [d for _, d in ctrl]
        best = None
        for k in range(1, len(ctrl) + 1):
            for rname, fn in [("merge", rule_merge_k), ("multi", rule_multi_k)]:
                r = fn(libs, k)
                if not len(r):
                    continue
                j = jaccard(r, cons)[0]
                ex = n_exact(r, cons, tol=1)
                row[f"{rname}_k{k}_n"] = len(r)
                row[f"{rname}_k{k}_jaccard"] = round(j, 4)
                row[f"{rname}_k{k}_exact_pm1"] = ex
                print(f"   rule {rname} k>={k}: {len(r)} intervals, bp Jaccard {j:.4f}, consensus intervals matched +-1bp {ex}/{len(cons)}", flush=True)
                if best is None or j > best[2]:
                    best = (rname, k, j, ex)
        row["best_rule"] = f"{best[0]}_k{best[1]}" if best else None
        row["best_jaccard"] = best[2] if best else None
        print(" summary:", {k: v for k, v in row.items() if not k.startswith(("merge_", "multi_", "ctrl_libs", "mut_libs"))}, flush=True)
        summ.append(row)
    pd.DataFrame(summ).to_csv(OUT / "consensus_provenance_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
