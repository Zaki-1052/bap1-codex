# research/reviews/opus_audit/code_main/verify/code/verify_matched_fullpairs.py
"""Independent check of CM-F1's effect on the compartment-matched contrasts (verifier of unit code_main).

Re-implements (own code, not importing compartment_axis / compartment_matched) the domains-minus-quiet
and active-minus-quiet contrasts within control adult PC1 quintile x distance-to-control-H3K27ac stratum,
territory-weighted, averaged over units, for adult RING1B (4 same-run pairs) and P12 H3K27me3 (2 dates),
from (a) the Opus half-pair parquets and (b) all-pair parquets from work/retained/polycomb/bam_fragments.
RING1B full-pair files are named Ring1B{ctrl,mut}N there; they are matched to the Opus files by
containment of chr19 (left, span) keys.
Usage: python verify_matched_fullpairs.py OUT_PREFIX
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PC1 = "/data2/codex/work/retained/contacts/pc1_bins.parquet"
AC = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
HALF = Path("/data2/codex/work/retained/opus/fragments")
FULL = Path("/data2/codex/work/retained/polycomb/bam_fragments")
CH = [f"chr{i}" for i in range(1, 20)]
CLS = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
EDGES = [1, 5000, 20000, 100000, 500000]


def log(*a):
    print(datetime.now(timezone.utc).strftime("%H:%M:%S"), *a, flush=True)


def annotate():
    z = np.load(LAB)
    pc = pd.read_parquet(PC1, columns=["chrom", "start", "end", "adult_ctrl"])
    pc = pc[pc.chrom.isin(CH)].copy()
    pc["q"] = pd.qcut(pc.adult_ctrl, 5, labels=False)
    ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    ann = {}
    for c in CH:
        lab = z[f"lab_{c}"]
        nb = lab.size
        q = np.full(nb, -1, dtype=np.int8)
        sub = pc[pc.chrom == c]
        for s, e, v in zip(sub.start.to_numpy(), sub.end.to_numpy(), sub.q.to_numpy()):
            q[s // 50: min(e // 50, nb)] = v
        iv = ac[ac.chrom == c].sort_values(["start", "end"])
        # merge overlapping / touching intervals
        st, en = iv.start.to_numpy(), iv.end.to_numpy()
        runmax = np.maximum.accumulate(en)
        newblk = np.r_[True, st[1:] > runmax[:-1]]
        bid = np.cumsum(newblk) - 1
        ms = pd.Series(st).groupby(bid).min().to_numpy()
        me = pd.Series(en).groupby(bid).max().to_numpy()
        cen = np.arange(nb, dtype=np.int64) * 50 + 25
        # distance to nearest merged interval: 0 inside [ms, me); else gap to nearest edge
        k = np.searchsorted(ms, cen, side="right")  # intervals with start <= cen
        left_end = np.where(k > 0, me[np.maximum(k - 1, 0)], -10**12)
        right_start = np.where(k < len(ms), ms[np.minimum(k, len(ms) - 1)], 10**13)
        inside = cen < left_end
        d = np.minimum(cen - left_end, right_start - cen)
        d[inside] = 0
        ds = np.digitize(d, EDGES).astype(np.int8)
        ann[c] = (lab, q, ds)
    return ann


def tally(path, ann):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    arr = np.zeros((8, 5, 6), dtype=np.int64)
    for ci in range(1, 20):
        lab, q, ds = ann[f"chr{ci}"]
        sub = t[t.ch == ci]
        b = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // 50, lab.size - 1)
        keep = q[b] >= 0
        np.add.at(arr, (lab[b][keep], q[b][keep], ds[b][keep]), 1)
    return arr


def territory(ann):
    arr = np.zeros((8, 5, 6), dtype=np.int64)
    for c in CH:
        lab, q, ds = ann[c]
        keep = q >= 0
        np.add.at(arr, (lab[keep], q[keep], ds[keep]), 1)
    return arr


def contrasts(libs, counts, terr):
    """libs: DataFrame name, unit, genotype. counts: name -> (8,5,6) array."""
    rows = []
    for focal, fi in [("me3_only", 6), ("active", 4)]:
        for unit, g in libs.groupby("unit"):
            eff = {}
            for geno in ["ctrl", "mut"]:
                ls = []
                for n in g[g.genotype == geno].name:
                    a = counts[n]
                    tot = a[:7].sum()
                    quiet = a[0] + a[1]
                    ls.append((np.log2((a[fi] + 0.5) / tot), np.log2((quiet + 0.5) / tot), (a[fi] > 0) & (quiet > 0)))
                eff[geno] = (np.mean([x[0] for x in ls], axis=0), np.mean([x[1] for x in ls], axis=0),
                             np.all([x[2] for x in ls], axis=0))
            c = (eff["mut"][0] - eff["ctrl"][0]) - (eff["mut"][1] - eff["ctrl"][1])
            present = eff["mut"][2] & eff["ctrl"][2]
            w = terr[fi].astype(float)
            for pcname, qsel in [("all", [0, 1, 2, 3, 4]), ("B(q0-1)", [0, 1]), ("A(q3-4)", [3, 4])]:
                ww = np.zeros_like(w)
                ww[qsel] = w[qsel]
                ww = ww * present
                rows.append({"focal": focal, "pc": pcname, "unit": unit, "contrast": float((c * ww).sum() / ww.sum())})
    return pd.DataFrame(rows)


def main(prefix):
    log("start")
    ann = annotate()
    terr = territory(ann)
    log("annotation done; me3_only Mb", terr[6].sum() * 50 / 1e6)
    meta = pd.read_csv(META, sep="\t", dtype=str).set_index("public_name")
    # P12 H3K27me3
    sets = []
    for g in ["Ctrl", "Mut"]:
        for i in range(1, 5):
            n = f"H3K27me3Early{g}{i}"
            sets.append({"mark": "me3_P12", "name": n, "unit": meta.loc[n, "collection_date"], "genotype": g.lower(),
                         "half": HALF / f"{n}.parquet", "full": FULL / f"{n}.parquet"})
    # RING1B mapping by chr19 key containment
    fulls = sorted(FULL.glob("Ring1B*.parquet"))
    fkeys = {}
    for f in fulls:
        t = pq.read_table(f, columns=["ch", "left", "span"]).to_pandas()
        t = t[t.ch == 19]
        fkeys[f] = set(zip(t.left.to_numpy().tolist(), t.span.to_numpy().tolist()))
    for h in sorted(HALF.glob("RING1B_*.parquet")):
        t = pq.read_table(h, columns=["ch", "left", "span"]).to_pandas()
        t = t[t.ch == 19]
        hk = set(zip(t.left.to_numpy().tolist(), t.span.to_numpy().tolist()))
        frac = {f.name: len(hk & fkeys[f]) / len(hk) for f in fulls}
        best = max(frac, key=frac.get)
        _, run, idx, geno = h.stem.split("_")
        log(h.name, "->", best, round(frac[best], 5), "next", sorted(frac.values())[-2])
        sets.append({"mark": "ring1b", "name": h.stem, "unit": f"{run}_pair{(int(idx) + 1) // 2}", "genotype": geno,
                     "half": h, "full": FULL / best, "containment": frac[best]})
    S = pd.DataFrame(sets)
    S.to_csv(prefix + "_libraries.tsv", sep="\t", index=False)
    out = []
    for src in ["half", "full"]:
        counts = {}
        for _, r in S.iterrows():
            counts[r["name"]] = tally(r[src], ann)
        log(src, "tallied")
        for mark, g in S.groupby("mark"):
            c = contrasts(g, counts, terr)
            c["mark"] = mark
            c["source"] = src
            out.append(c)
    O = pd.concat(out)
    O.to_csv(prefix + "_units.tsv", sep="\t", index=False)
    M = O.groupby(["mark", "focal", "pc", "source"]).contrast.agg(["mean", "min", "max", "count", lambda x: int((x < 0).sum())])
    M.columns = ["mean", "min", "max", "n_units", "n_neg"]
    M.to_csv(prefix + "_summary.tsv", sep="\t")
    print(M.round(4).to_string())
    log("end")


if __name__ == "__main__":
    main(sys.argv[1])
