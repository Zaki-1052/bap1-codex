# research/investigations/ub_composition/lab_trace/code/heldout_density.py
"""Held-out density matching, H3K27me3 late peaks vs quiet windows, with stricter quiet windows.

Density for matching is taken from the CONTROL libraries of two collection dates (selection
dates); the mutant/control change is measured only in the other two dates (evaluation dates),
so the outcome libraries never enter the matching variable. All 6 ways of choosing two
selection dates are run. Density = mean selection-date control signal / bins in the region,
pooled deciles over both sets. Outcome = within-date log2(sum mut / sum ctrl) over the regions
in a decile, averaged over the two evaluation dates (depth_q30u scale unless stated).

Quiet-window subsets:
  all      the 15,000 windows of quiet_windows.py (control-only exclusion)
  strict5  additionally no bin within 5 kb of ANY mutant or consensus peak of H2AK119ub (both
           versions), H3K27me3, H3K27ac, H3K4me3, ATAC or RING1B (Func_annotation_v2 Epi folder)
           or any DiffBind-tested adult H2AK119ub full peak (up, down, invariant)
H3K27me3 subsets: all, and those not touching any DiffBind-tested H2AK119ub full peak.
Writes heldout_density.tsv (per split x decile) and heldout_density_summary.tsv.
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BIN, FLANK = 50, 5000
LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
DATES = {"2023-09-27": (["Ctrl1"], ["Mut1"]), "2024-01-03": (["Ctrl2"], ["Mut2"]),
         "2024-07-25": (["Ctrl3", "Ctrl4"], ["Mut3", "Mut4"]), "2025-05-14": (["Ctrl5", "Ctrl6"], ["Mut5", "Mut6"])}
EPI = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
EXCL = [EPI / f for f in ["K119ub_mut.bed", "K119ub_mut_v3.bed", "K119ub_consensus.bed", "K119ub_consensus_v3.bed",
                          "K27me3_mut.bed", "K27me3_consensus.bed", "K27ac_mut.bed", "K27ac_consensus.bed",
                          "K4me3_mut.bed", "K4me3_consensus.bed", "ATAC_mut.bed", "ATAC_consensus.bed",
                          "adult_mut_Ring1B.bed", "adult_consensus_Ring1B.bed"]] + \
       [Path(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed") for k in ["up", "down", "invariant"]]
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"


def near_mask():
    z = np.load(LABELS)
    sizes = {f"chr{i}": z[f"lab_chr{i}"].size for i in range(1, 20)}
    beds = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                                  dtype={0: str}, comment="#") for p in EXCL])
    out, ovl = {}, {}
    w = FLANK // BIN
    for ch, nb in sizes.items():
        d = beds[beds.chrom == ch]
        diff = np.zeros(nb + 1, dtype=np.int64)
        b0 = np.clip(d.start.to_numpy(np.int64) // BIN - w, 0, nb)
        b1 = np.clip((d.end.to_numpy(np.int64) - 1) // BIN + 1 + w, 0, nb)
        np.add.at(diff, b0, 1)
        np.add.at(diff, b1, -1)
        out[ch] = np.cumsum(diff[:nb]) > 0
        ovl[ch] = z[f"ovl_{ch}"]
    return out, ovl


def load(res, s, near, ovl):
    d = pd.read_csv(res / f"region_matrix_{s}_depth_q30u.tsv.gz", sep="\t")
    b0 = (d.start // BIN).astype(int).to_numpy()
    b1 = ((d.end - 1) // BIN + 1).astype(int).to_numpy()
    d["near_any"] = [near[c][x:y].any() for c, x, y in zip(d.chrom, b0, b1)]
    d["touch_tested_ub"] = [(ovl[c][x:y] > 0).any() for c, x, y in zip(d.chrom, b0, b1)]
    d["nb"] = b1 - b0
    return d


def main():
    res = Path(sys.argv[1])
    near, ovl = near_mask()
    me3 = load(res, "me3late", near, ovl)
    qw = load(res, "quietwin", near, ovl)
    print("quiet windows:", len(qw), "strict5 (no peak of any kind within 5 kb):", int((~qw.near_any).sum()),
          "| me3 not touching tested ub peaks:", int((~me3.touch_tested_ub).sum()), "of", len(me3), flush=True)
    sets = {"me3_all": me3, "me3_noUbPeak": me3[~me3.touch_tested_ub],
            "quiet_all": qw, "quiet_strict5": qw[~qw.near_any]}
    rows = []
    for sel in itertools.combinations(DATES, 2):
        ev = [d for d in DATES if d not in sel]
        sel_ctrl = [l for d in sel for l in DATES[d][0]]
        for mname, qname in [("me3_all", "quiet_all"), ("me3_all", "quiet_strict5"), ("me3_noUbPeak", "quiet_strict5")]:
            parts = []
            for nm in (mname, qname):
                d = sets[nm].copy()
                d["dens"] = d[sel_ctrl].mean(axis=1) / d.nb
                d["grp"] = "me3" if nm.startswith("me3") else "quiet"
                parts.append(d)
            p = pd.concat(parts, ignore_index=True)
            p = p[p.dens > 0]
            p["dec"] = pd.qcut(p.dens.rank(method="first"), 10, labels=False) + 1
            for i, g in p.groupby("dec"):
                r = {"selection_dates": "+".join(sel), "comparison": f"{mname} vs {qname}", "decile": i}
                for k, gg in g.groupby("grp"):
                    r[f"n_{k}"] = len(gg)
                    vals = []
                    for d in ev:
                        ct, mu = DATES[d]
                        vals.append(np.log2(gg[mu].mean(axis=1).sum() / gg[ct].mean(axis=1).sum()))
                    r[f"ros_{k}"] = float(np.mean(vals))
                rows.append(r)
    out = pd.DataFrame(rows)
    out["diff"] = out.ros_me3 - out.ros_quiet
    out.to_csv(res / "heldout_density.tsv", sep="\t", index=False)
    ok = out[(out.n_me3 >= 100) & (out.n_quiet >= 100)]
    summ = ok.groupby(["comparison", "decile"]).agg(n_splits=("diff", "size"), ros_me3=("ros_me3", "mean"),
                                                   ros_quiet=("ros_quiet", "mean"), diff_mean=("diff", "mean"),
                                                   diff_min=("diff", "min"), diff_max=("diff", "max"),
                                                   n_me3=("n_me3", "mean"), n_quiet=("n_quiet", "mean")).reset_index()
    # quiet windows overall (all deciles), held-out, for the share of quiet territory that falls
    summ.to_csv(res / "heldout_density_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))
    allq = out.groupby(["comparison", "decile"])[["n_quiet", "ros_quiet", "n_me3", "ros_me3"]].mean().round(3)
    print(allq.to_string())


if __name__ == "__main__":
    main()
