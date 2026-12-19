# research/reviews/opus_audit/code_delegates_1/verify/code/v7_density_unit.py
"""Verifier step V7: matched-density gap with density per bin vs per non-N base (tests F3).

Same design as v3 Part B (my midpoint share scale, my re-implementation of heldout_density.py),
with two density units: per 50 bp bin (as heldout_density.py) and per non-N base (sum of rf*50 over
the region's bins). Quiet subsets: strict5 (original families) and heldout_mutpeaks (non-circular
filter from v3). Also reports, per decile, the mean log2 density of each group in the per-non-N unit
(within-decile imbalance).
"""
import itertools
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import v3_strict_filter as v3  # noqa: E402  (my own module: near(), FAM, read_bed, paths)

BIN = 50


def rf_sum(reg, z):
    out = np.zeros(len(reg))
    for c, sub in reg.groupby("chrom"):
        rf = z[f"rf_{c}"].astype(np.float64)
        cs = np.concatenate([[0], np.cumsum(rf)])
        b0 = sub.start.to_numpy(np.int64) // BIN
        b1 = np.minimum((sub.end.to_numpy(np.int64) - 1) // BIN + 1, rf.size)
        out[sub.index.to_numpy()] = (cs[b1] - cs[b0]) * BIN
    return out


def main():
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "start", flush=True)
    z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
    lib = pd.read_csv(v3.STATS, sep="\t")
    lib["genotype"] = np.where(lib.public_name.str.contains("Mut"), "mut", "ctrl")
    lib = lib.sort_values(["collection_date", "genotype", "public_name"]).reset_index(drop=True)
    den = lib.n_readable_mid.to_numpy() / 1e6
    dates = sorted(lib.collection_date.unique())
    gidx = {d: (lib.index[(lib.collection_date == d) & (lib.genotype == "ctrl")].to_numpy(),
                lib.index[(lib.collection_date == d) & (lib.genotype == "mut")].to_numpy()) for d in dates}
    qw = pd.read_csv(v3.V / "v2_regions_quietwin.tsv.gz", sep="\t")
    me = pd.read_csv(v3.V / "v2_regions_me3late.tsv.gz", sep="\t")
    xq = np.load(v3.V / "v2_counts_quietwin.npy") / den
    xm = np.load(v3.V / "v2_counts_me3late.npy") / den
    for f, paths in v3.FAM.items():
        qw[f] = v3.near(qw, v3.read_bed(paths))
    mutfiles = sorted(p for p in v3.SUB.glob("*H2AK119ub*subtracted.bed")
                      if not p.name.startswith(".") and p.name[:6] in v3.PREFIX and ("_mut" in p.name or "-mut-" in p.name))
    assert len(mutfiles) == 6
    per_date_mut = {}
    for p in mutfiles:
        per_date_mut.setdefault(v3.PREFIX[p.name[:6]], []).append(p)
    units = {"per_bin": (((me.end - 1) // BIN + 1 - me.start // BIN).to_numpy() * BIN,
                         ((qw.end - 1) // BIN + 1 - qw.start // BIN).to_numpy() * BIN),
             "per_nonN_base": (rf_sum(me, z), rf_sum(qw, z))}

    def ros(x, d):
        ct, mu = gidx[d]
        return float(np.log2(x[:, mu].mean(1).sum() / x[:, ct].mean(1).sum()))

    rows = []
    for sel in itertools.combinations(dates, 2):
        ev = [d for d in dates if d not in sel]
        selc = np.concatenate([gidx[d][0] for d in sel])
        hb = v3.near(qw, v3.read_bed([p for d in sel for p in per_date_mut[d]]))
        subsets = {"strict5": ~(qw.ub_outcome | qw.other).to_numpy(), "heldout_mutpeaks": ~(qw.other.to_numpy() | hb)}
        for uname, (lm, lq) in units.items():
            for sname, qm in subsets.items():
                dens = np.concatenate([xm[:, selc].mean(1) / lm, xq[qm][:, selc].mean(1) / lq[qm]])
                dn = np.concatenate([xm[:, selc].mean(1) / units["per_nonN_base"][0],
                                     xq[qm][:, selc].mean(1) / units["per_nonN_base"][1][qm]])
                grp = np.array(["me3"] * len(xm) + ["quiet"] * int(qm.sum()))
                X = np.vstack([xm, xq[qm]])
                keep = dens > 0
                dens, dn, grp, X = dens[keep], dn[keep], grp[keep], X[keep]
                dec = pd.qcut(pd.Series(dens).rank(method="first"), 10, labels=False).to_numpy() + 1
                for i in range(1, 11):
                    r = {"selection": "+".join(sel), "unit": uname, "quiet_subset": sname, "decile": i}
                    for k in ["me3", "quiet"]:
                        mm = (dec == i) & (grp == k)
                        r[f"n_{k}"] = int(mm.sum())
                        r[f"ros_{k}"] = float(np.mean([ros(X[mm], d) for d in ev])) if mm.sum() else np.nan
                        r[f"log2dens_nonN_{k}"] = float(np.log2(dn[mm]).mean()) if mm.sum() else np.nan
                    rows.append(r)
    B = pd.DataFrame(rows)
    B["diff"] = B.ros_me3 - B.ros_quiet
    B["dens_gap_me3_minus_quiet"] = B.log2dens_nonN_me3 - B.log2dens_nonN_quiet
    B.to_csv(Path(sys.argv[1]) / "v7_density_unit_deciles.tsv", sep="\t", index=False)
    ok = B[(B.n_me3 >= 100) & (B.n_quiet >= 100)]
    S = ok.groupby(["unit", "quiet_subset", "decile"]).agg(
        n_splits=("diff", "size"), ros_me3=("ros_me3", "mean"), ros_quiet=("ros_quiet", "mean"),
        diff_mean=("diff", "mean"), diff_min=("diff", "min"), diff_max=("diff", "max"),
        dens_gap=("dens_gap_me3_minus_quiet", "mean")).reset_index()
    S.to_csv(Path(sys.argv[1]) / "v7_density_unit_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(S.round(3).to_string(index=False))
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "done", flush=True)


if __name__ == "__main__":
    main()
