# research/reviews/opus_audit/norm_compare/code/aggregate.py
"""Collect the per-library count passes into tables and matrices.

Writes
  results/library_counts.tsv            one row per library: depth N (readable midpoints), class, overlay,
                                        Hox and far-mask counts
  SCRATCH/matrices/{system}_{mark}_bin1k.npy, _bin10k.npy   libraries x readable-territory bins
  SCRATCH/matrices/{system}_{mark}_bins.tsv                 bin coordinates, readable fraction, peak-free flag
  SCRATCH/matrices/{system}_{mark}_peaks.tsv.gz             consensus-peak counts (columns = libraries)
Gate: depth-scale class effects for adult H2AK119ub must reproduce Opus O1 (active +0.330, me3_only -0.165).
"""
import json

import numpy as np
import pandas as pd

from config import BIN, CHROMS, COUNTS, MASKS, SCRATCH, UNIT, all_libraries

MAT = SCRATCH / "matrices"
CLS = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]


def load(name, suffix=""):
    f = np.load(COUNTS / f"{name}{suffix}.npz")
    meta = json.loads(str(f["meta"]))
    row = dict(meta)
    row.update({f"n_{c}": int(v) for c, v in zip(CLS, f["cls"])})
    row.update({f"n_ov_{k}": int(v) for k, v in zip(["none", "up", "down", "invariant"], f["ovl"])})
    row.update(n_hox=int(f["hox"]), n_far100=int(f["far100"]), n_far100_nodb=int(f["far100_nodb"]))
    row["N"] = int(f["cls"][:7].sum())
    return row, f["bin1k"], f["peaks"]


def bin_table(system):
    mk = np.load(MASKS / f"{system}.npz")
    rows = []
    for c in CHROMS:
        rf = mk[f"rf1k_{c}"]
        pf = mk[f"peakfree10k_{c}"]
        n1k = rf.size
        rows.append(pd.DataFrame({"chrom": c, "start": np.arange(n1k) * 1000, "rf": rf,
                                  "peakfree10k": np.repeat(pf, 10)[:n1k]}))
    return pd.concat(rows, ignore_index=True)


def main(suffix=""):
    libs = all_libraries(include_k36=bool(suffix))
    if suffix:
        # downsampled or variant passes exist only for some libraries
        libs = libs[[(COUNTS / f"{n}{suffix}.npz").exists() for n in libs.name]]
        if libs.empty:
            raise SystemExit(f"no count files with suffix {suffix}")
    MAT.mkdir(parents=True, exist_ok=True)
    rows = []
    for (system, mark), sub in libs.groupby(["system", "mark"], sort=False):
        bins = bin_table(system)
        mats, pks = [], []
        for r in sub.itertuples():
            row, b1k, pk = load(r.name, suffix)
            row.update(sex=r.sex, age=r.age)
            rows.append(row)
            if b1k.size != len(bins):
                raise RuntimeError(f"{r.name}: {b1k.size} 1 kb bins != {len(bins)}")
            mats.append(b1k)
            pks.append(pk)
        M = np.vstack(mats)
        # 10 kb bins: sum ten consecutive 1 kb bins within each chromosome
        b10 = []
        keys = []
        for c in CHROMS:
            idx = np.flatnonzero(bins.chrom.to_numpy() == c)
            n = idx.size
            n10 = (n + 9) // 10
            pad = np.zeros((M.shape[0], n10 * 10), dtype=np.int64)
            pad[:, :n] = M[:, idx]
            b10.append(pad.reshape(M.shape[0], n10, 10).sum(axis=2))
            rfp = np.zeros(n10 * 10, dtype=np.float32)
            rfp[:n] = bins.rf.to_numpy()[idx]
            pfp = np.zeros(n10 * 10, dtype=bool)
            pfp[:n] = bins.peakfree10k.to_numpy()[idx]
            keys.append(pd.DataFrame({"chrom": c, "start": np.arange(n10) * 10000,
                                      "rf": rfp.reshape(n10, 10).mean(axis=1),
                                      "peakfree": pfp.reshape(n10, 10).all(axis=1)}))
        tag = f"{system}_{mark}{suffix}"
        np.save(MAT / f"{tag}_bin1k.npy", M)
        np.save(MAT / f"{tag}_bin10k.npy", np.hstack(b10))
        if not suffix:
            bins.to_csv(MAT / f"{system}_bins1k.tsv.gz", sep="\t", index=False)
            pd.concat(keys, ignore_index=True).to_csv(MAT / f"{system}_bins10k.tsv.gz", sep="\t", index=False)
        P = pd.DataFrame(np.vstack(pks).T, columns=list(sub.name))
        P.to_csv(MAT / f"{tag}_peaks.tsv.gz", sep="\t", index=False)
    lc = pd.DataFrame(rows)
    out = UNIT / "results" / f"library_counts{suffix}.tsv"
    lc.to_csv(out, sep="\t", index=False)
    if not suffix:
        gate(lc)


def gate(lc):
    s = lc[(lc.system == "adult") & (lc.mark == "H2AK119ub")].copy()
    eff = {}
    for c in ["active", "me3_only"]:
        s["l"] = np.log2(s[f"n_{c}"] / s.N)
        d = s.groupby(["unit", "genotype"]).l.mean().unstack()
        eff[c] = float((d.mut - d.ctrl).mean())
    print("gate (depth-scale effects, adult H2AK119ub):", {k: round(v, 3) for k, v in eff.items()})
    if abs(eff["active"] - 0.330) > 0.002 or abs(eff["me3_only"] + 0.165) > 0.002:
        raise SystemExit("GATE FAILED: does not reproduce Opus O1 depth-scale effects")
    print("gate passed")


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else "")
