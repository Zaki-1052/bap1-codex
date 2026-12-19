# research/reviews/opus_audit/code_delegates_1/verify/code/v3_strict_filter.py
"""Verifier step V3: is lab_trace's strict5 quiet filter outcome-conditioned (tests F4)?

Inputs: the 15,000 quiet windows and 15,369 H3K27me3 late regions (coordinates from the
delegate's files), and my own midpoint share counts (v2_counts_*.npy, divided by readable
midpoints). Proximity is computed independently with interval arithmetic: a window is "near"
a BED family if any interval of the family lies within 5,000 bp of the window
(peak.start < win.end + 5000 and peak.end > win.start - 5000).

Families:
  ub_outcome : Epi K119ub_mut, K119ub_mut_v3, K119ub_consensus, K119ub_consensus_v3 and the adult
               DiffBind up/down/invariant full peaks (all built with the 12 outcome libraries)
  other      : Epi *_mut and *_consensus of K27me3, K27ac, K4me3, ATAC, and adult RING1B
  heldout_ub : per-library SEACR peaks of the MUTANT H2AK119ub libraries from the two
               selection dates only (split-specific; never uses the evaluation libraries)
Part A: held-out ratio of sums by window group, per collection date (no matching).
Part B: the delegate's matching design re-implemented: density = mean selection-date control
  share / bins; pooled deciles of me3late + quiet subset (dens > 0); outcome = mean over the two
  evaluation dates of log2(sum of date-mean mut / sum of date-mean ctrl); all 6 splits.
  Quiet subsets: all, strict5 (ub_outcome | other), other_only (other), heldout (other | heldout_ub).
"""
import itertools
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

BIN, W = 50, 5000
V = Path("/data2/codex/work/scratch/opus_audit/code_delegates_1_verify")
LT = Path("/data2/codex/research/investigations/ub_composition/lab_trace/results")
STATS = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v1_library_stats.tsv")
EPI = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
SUB = Path("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles")
PI = Path("/data2/codex/repos/early-modality/data/PI/adult")
FAM = {
    "ub_outcome": [EPI / f"{x}.bed" for x in ["K119ub_mut", "K119ub_mut_v3", "K119ub_consensus", "K119ub_consensus_v3"]]
    + [PI / f"K119ub_fullpeak_{k}.bed" for k in ["up", "down", "invariant"]],
    "other": [EPI / f"{m}_{k}.bed" for m in ["K27me3", "K27ac", "K4me3", "ATAC"] for k in ["mut", "consensus"]]
    + [EPI / "adult_mut_Ring1B.bed", EPI / "adult_consensus_Ring1B.bed"],
}
# per-library mutant H2AK119ub SEACR files, keyed by collection date (file prefix = date)
PREFIX = {"230927": "2023-09-27", "240103": "2024-01-03", "240725": "2024-07-25", "250514": "2025-05-14"}


def read_bed(paths):
    d = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                               dtype={0: str}, comment="#") for p in paths], ignore_index=True)
    return d


def near(win, bed):
    """Boolean per window: any interval within W bp (interval arithmetic, per chromosome)."""
    out = np.zeros(len(win), dtype=bool)
    for c, w in win.groupby("chrom"):
        b = bed[bed.chrom == c].sort_values("start")
        if len(b) == 0:
            continue
        bs = b.start.to_numpy(np.int64)
        be_max = np.maximum.accumulate(b.end.to_numpy(np.int64))  # running max end, for sorted starts
        lo = w.start.to_numpy(np.int64) - W
        hi = w.end.to_numpy(np.int64) + W
        # last interval with start < hi; it overlaps if the running max end up to it > lo
        k = np.searchsorted(bs, hi, side="left") - 1
        ok = k >= 0
        res = np.zeros(len(w), dtype=bool)
        res[ok] = be_max[k[ok]] > lo[ok]
        out[w.index.to_numpy()] = res
    return out


def main():
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "start", flush=True)
    lib = pd.read_csv(STATS, sep="\t")
    lib["genotype"] = np.where(lib.public_name.str.contains("Mut"), "mut", "ctrl")
    lib = lib.sort_values(["collection_date", "genotype", "public_name"]).reset_index(drop=True)
    den = lib.n_readable_mid.to_numpy() / 1e6
    dates = sorted(lib.collection_date.unique())
    gidx = {d: (lib.index[(lib.collection_date == d) & (lib.genotype == "ctrl")].to_numpy(),
                lib.index[(lib.collection_date == d) & (lib.genotype == "mut")].to_numpy()) for d in dates}

    qw = pd.read_csv(V / "v2_regions_quietwin.tsv.gz", sep="\t")
    me = pd.read_csv(V / "v2_regions_me3late.tsv.gz", sep="\t")
    xq = np.load(V / "v2_counts_quietwin.npy") / den
    xm = np.load(V / "v2_counts_me3late.npy") / den
    # sanity: the quiet window coordinates are the delegate's sampled windows
    ref = pd.read_csv(LT / "quietwin_regions.tsv.gz", sep="\t")
    assert (ref[["chrom", "start", "end"]].to_numpy() == qw[["chrom", "start", "end"]].to_numpy()).all()

    for f, paths in FAM.items():
        for p in paths:
            assert p.exists(), p
        qw[f] = near(qw, read_bed(paths))
    # first attempt used the glob "*_mut*H2AK119ub*", which missed the hyphenated 240725 names and caught
    # macOS "._" resource files; select by name instead (adult dates only, no dot files)
    mutfiles = sorted(p for p in SUB.glob("*H2AK119ub*subtracted.bed")
                      if not p.name.startswith(".") and p.name[:6] in PREFIX and ("_mut" in p.name or "-mut-" in p.name))
    assert len(mutfiles) == 6, mutfiles
    per_date_mut = {}
    for p in mutfiles:
        per_date_mut.setdefault(PREFIX[p.name[:6]], []).append(p)
    print({d: [p.name[:40] for p in v] for d, v in per_date_mut.items()}, flush=True)

    # ---------- Part A: held-out ratio of sums by group, per date ----------
    def ros(x, d):
        ct, mu = gidx[d]
        return float(np.log2(x[:, mu].mean(1).sum() / x[:, ct].mean(1).sum()))

    groups = {
        "all": np.ones(len(qw), bool),
        "strict5_kept": ~(qw.ub_outcome | qw.other),
        "touch_ub_outcome": qw.ub_outcome.to_numpy(),
        "other_only_removed": (qw.other & ~qw.ub_outcome).to_numpy(),
        "kept_without_ub_outcome_filter": ~qw.other.to_numpy(),
    }
    rows = []
    for g, m in groups.items():
        per = [ros(xq[m], d) for d in dates]
        rows.append({"group": g, "n_windows": int(m.sum()), **{d: v for d, v in zip(dates, per)}, "mean_dates": float(np.mean(per))})
    A = pd.DataFrame(rows)
    A.to_csv(Path(sys.argv[1]) / "v3_groups.tsv", sep="\t", index=False)
    print(A.round(3).to_string(index=False), flush=True)

    # held-out mutant-peak filter: for each pair of selection dates, windows near mutant peaks of those dates;
    # evaluate on the two other dates
    rowsH = []
    for sel in itertools.combinations(dates, 2):
        ev = [d for d in dates if d not in sel]
        hb = near(qw, read_bed([p for d in sel for p in per_date_mut[d]]))
        for g, m in {"near_selection_date_mut_peaks": hb & ~qw.other.to_numpy(),
                     "kept_heldout_filter": ~hb & ~qw.other.to_numpy()}.items():
            rowsH.append({"selection": "+".join(sel), "group": g, "n_windows": int(m.sum()),
                          "ros_eval_mean": float(np.mean([ros(xq[m], d) for d in ev]))})
        qw[f"hb_{'+'.join(sel)}"] = hb
    H = pd.DataFrame(rowsH)
    H.to_csv(Path(sys.argv[1]) / "v3_heldout_mutpeak_groups.tsv", sep="\t", index=False)
    print(H.round(3).to_string(index=False), flush=True)
    print(H.groupby("group")[["n_windows", "ros_eval_mean"]].agg(["mean", "min", "max"]).round(3).to_string(), flush=True)

    # ---------- Part B: matched deciles ----------
    nb_q = ((qw.end - 1) // BIN + 1 - qw.start // BIN).to_numpy()
    nb_m = ((me.end - 1) // BIN + 1 - me.start // BIN).to_numpy()
    rowsB = []
    for sel in itertools.combinations(dates, 2):
        ev = [d for d in dates if d not in sel]
        selc = np.concatenate([gidx[d][0] for d in sel])
        hb = qw[f"hb_{'+'.join(sel)}"].to_numpy()
        subsets = {"all": np.ones(len(qw), bool), "strict5": ~(qw.ub_outcome | qw.other).to_numpy(),
                   "other_only": ~qw.other.to_numpy(), "heldout_mutpeaks": ~(qw.other.to_numpy() | hb)}
        for sname, qm in subsets.items():
            dens = np.concatenate([xm[:, selc].mean(1) / nb_m, xq[qm][:, selc].mean(1) / nb_q[qm]])
            grp = np.array(["me3"] * len(xm) + ["quiet"] * int(qm.sum()))
            X = np.vstack([xm, xq[qm]])
            keep = dens > 0
            dens, grp, X = dens[keep], grp[keep], X[keep]
            dec = pd.qcut(pd.Series(dens).rank(method="first"), 10, labels=False).to_numpy() + 1
            for i in range(1, 11):
                r = {"selection": "+".join(sel), "quiet_subset": sname, "decile": i}
                for k in ["me3", "quiet"]:
                    mm = (dec == i) & (grp == k)
                    r[f"n_{k}"] = int(mm.sum())
                    r[f"ros_{k}"] = float(np.mean([ros(X[mm], d) for d in ev])) if mm.sum() > 0 else np.nan
                rowsB.append(r)
    B = pd.DataFrame(rowsB)
    B["diff"] = B.ros_me3 - B.ros_quiet
    B.to_csv(Path(sys.argv[1]) / "v3_matched_deciles.tsv", sep="\t", index=False)
    ok = B[(B.n_me3 >= 100) & (B.n_quiet >= 100)]
    S = ok.groupby(["quiet_subset", "decile"]).agg(n_splits=("diff", "size"), ros_me3=("ros_me3", "mean"),
                                                 ros_quiet=("ros_quiet", "mean"), diff_mean=("diff", "mean"),
                                                 diff_min=("diff", "min"), diff_max=("diff", "max"),
                                                 n_quiet=("n_quiet", "mean")).reset_index()
    S.to_csv(Path(sys.argv[1]) / "v3_matched_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 200)
    print(S.round(3).to_string(index=False))
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "done", flush=True)


if __name__ == "__main__":
    main()
