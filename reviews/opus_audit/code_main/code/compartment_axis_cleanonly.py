# research/reviews/opus_audit/code_main/code/compartment_axis_cleanonly.py (audit sensitivity copy: as compartment_axis_fixedfrag.py, but 25 kb PC1 bins with clean == False get no quintile (excluded from matched contrasts); quintile cut points still from all bins)
"""O3: Does the change in each mark's library composition follow the control A/B compartment axis?

For every library, fragments (unique, MAPQ>=30, autosomal midpoints) are tallied by
  class (control-defined, labels_50bp.npz) x control adult PC1 quintile (25 kb HOMER bins, Astra's
  oriented table; positive = A) x distance from the nearest control H3K27ac peak edge (strata).
Outputs a long count table; unit-paired log2 mutant/control shares are computed in summarize step.
Units: collection date (public CUT&RUN) or same-run pair (RING1B).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = Path("/data2/codex/research/reviews/opus_audit/code_main/results/compartment_cleanonly")
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PC1 = "/data2/codex/work/retained/contacts/pc1_bins.parquet"
AC = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
PUB = Path("/data2/codex/work/retained/fragments")
OWN = Path("/data2/codex/work/scratch/opus_audit/code_main/fragments_fixed")
CHROMS = [f"chr{i}" for i in range(1, 20)]
BIN = 50
DIST_EDGES = [0, 1, 5000, 20000, 100000, 500000, 10**10]  # bp; 0 = inside peak
DIST_LAB = ["in_peak", "0-5kb", "5-20kb", "20-100kb", "100-500kb", ">500kb"]


def libraries():
    m = pd.read_csv(META, sep="\t", dtype=str)
    rows = []
    for _, r in m.iterrows():
        n = r.public_name
        for pre, mark, age in [("H2AK119ubLate", "ub", "adult"), ("H3K27acLate", "ac", "adult"),
                               ("H3K4me3", "k4", "adult"), ("H3K27me1Late", "me1", "adult")]:
            if n.startswith(pre):
                rows.append((n, str(PUB / f"{r.run_accession}.parquet"), mark, age, r.collection_date))
        for pre, mark in [("H2AK119ubEarly", "ub"), ("H3K27acEarly", "ac"), ("H3K27me3Early", "me3")]:
            if n.startswith(pre):
                rows.append((n, str(OWN / f"{n}.parquet"), mark, "P12", r.collection_date))
    for f in sorted(OWN.glob("RING1B_*.parquet")):
        _, run, idx, g = f.stem.split("_")
        unit = f"{run}_pair{(int(idx) + 1) // 2}"
        rows.append((f.stem, str(f), "ring1b", "adult", unit))
    df = pd.DataFrame(rows, columns=["name", "path", "mark", "age", "unit"])
    df["genotype"] = np.where(df.name.str.contains("Mut|_mut"), "mut", "ctrl")
    missing = [p for p in df.path if not Path(p).exists()]
    if missing:
        raise FileNotFoundError(missing)
    return df


def bin_annotations():
    z = np.load(LAB)
    pc = pd.read_parquet(PC1, columns=["chrom", "start", "end", "adult_ctrl", "P13_ctrl", "clean"])
    pc = pc[pc.chrom.isin(CHROMS)]
    q_adult = pd.qcut(pc.adult_ctrl, 5, labels=False)
    q_p13 = pd.qcut(pc.P13_ctrl, 5, labels=False)
    ac = pd.read_csv(AC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    ann = {}
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        nb = lab.size
        qa = np.full(nb, 255, dtype=np.uint8)
        qp = np.full(nb, 255, dtype=np.uint8)
        sub = pc[pc.chrom == c]
        sub = sub[sub.clean.astype(bool)]
        for s, e, a, p in zip(sub.start, sub.end, q_adult[sub.index], q_p13[sub.index]):
            qa[s // BIN:e // BIN] = a
            qp[s // BIN:e // BIN] = p
        # distance from bin centre to the nearest control H3K27ac interval edge
        iv = ac[ac.chrom == c].sort_values("start")
        st, en = iv.start.to_numpy(), iv.end.to_numpy()
        # merge
        ms, me = [], []
        for s, e in zip(st, en):
            if ms and s <= me[-1]:
                me[-1] = max(me[-1], e)
            else:
                ms.append(s); me.append(e)
        ms, me = np.array(ms), np.array(me)
        cen = np.arange(nb) * BIN + BIN // 2
        j = np.searchsorted(ms, cen, side="right") - 1
        inside = (j >= 0) & (cen < me[np.clip(j, 0, len(me) - 1)])
        dl = np.where(j >= 0, cen - me[np.clip(j, 0, len(me) - 1)], 10**10)
        jr = np.clip(j + 1, 0, len(ms) - 1)
        dr = np.where(j + 1 < len(ms), ms[jr] - cen, 10**10)
        d = np.minimum(np.abs(dl), np.abs(dr))
        d[inside] = 0
        ds = np.digitize(d, DIST_EDGES[1:-1], right=False).astype(np.uint8)
        ann[c] = (lab, qa, qp, ds)
    return ann


def count(path, ann):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    tot = np.zeros((8, 256, 6), dtype=np.int64)
    totp = np.zeros((8, 256, 6), dtype=np.int64)
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        lab, qa, qp, ds = ann[c]
        b = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab.size - 1)
        np.add.at(tot, (lab[b], qa[b], ds[b]), 1)
        np.add.at(totp, (lab[b], qp[b], ds[b]), 1)
    return tot, totp


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    libs = libraries()
    if len(sys.argv) > 1:
        libs = libs[libs.mark.isin(sys.argv[1].split(","))]
    ann = bin_annotations()
    classes = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
    rows = []
    for _, r in libs.iterrows():
        tot, totp = count(r.path, ann)
        for kind, arr in [("adultPC1", tot), ("P13PC1", totp)]:
            idx = np.argwhere(arr > 0)
            for ci, qi, di in idx:
                rows.append({"name": r["name"], "mark": r.mark, "age": r.age, "unit": r.unit, "genotype": r.genotype,
                             "pc_ref": kind, "cls": classes[ci], "pcq": int(qi) if qi < 255 else -1,
                             "dist": DIST_LAB[di], "n": int(arr[ci, qi, di])})
        print(r["name"], file=sys.stderr, flush=True)
    tag = sys.argv[1].replace(",", "_") if len(sys.argv) > 1 else "all"
    pd.DataFrame(rows).to_csv(OUT / f"counts_{tag}.tsv.gz", sep="\t", index=False)
    # territory (bins) table
    terr = []
    for c in CHROMS:
        lab, qa, qp, ds = ann[c]
        key = pd.DataFrame({"cls": lab, "pcq": qa.astype(int), "dist": ds})
        g = key.value_counts().reset_index(name="bins")
        g["chrom"] = c
        terr.append(g)
    T = pd.concat(terr).groupby(["cls", "pcq", "dist"]).bins.sum().reset_index()
    T["cls"] = T.cls.map(dict(enumerate(classes)))
    T["pcq"] = T.pcq.replace(255, -1)
    T["dist"] = T.dist.map(dict(enumerate(DIST_LAB)))
    T.to_csv(OUT / "territory_bins.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
