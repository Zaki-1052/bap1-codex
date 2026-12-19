# research/reviews/opus_audit/code_delegates_1/code/c15_strict_family_split.py
"""Audit check C15 (refines C3/F4): split the strict5 exclusion list in lab_trace/heldout_density.py by
which family of peak sets removes each quiet window:
  ub_outcome  K119ub_mut, K119ub_mut_v3, K119ub_consensus, K119ub_consensus_v3, DiffBind up/down/invariant
              (built from the same 12 H2AK119ub libraries that supply the outcome)
  other_marks K27me3/K27ac/K4me3/ATAC *_mut and *_consensus (other libraries; genotype-informed)
  ring1b      adult_mut_Ring1B, adult_consensus_Ring1B (other libraries; genotype-informed)
Reports held-out ratio of sums per family-exclusive group, and the matched-decile H3K27me3 minus quiet
comparison for a filter that excludes everything EXCEPT the ub_outcome family (not conditioned on the
outcome libraries). Original per-bin density and fragment-count scale, to isolate this one change."""
import itertools, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, "/data2/codex/research/investigations/ub_composition/lab_trace/code")
import heldout_density as H  # noqa: E402
LT = Path("/data2/codex/research/investigations/ub_composition/lab_trace/results")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/results")
EPI, PI = H.EPI, Path("/data2/codex/repos/early-modality/data/PI/adult")
FAM = {"ub_outcome": [EPI / f for f in ["K119ub_mut.bed", "K119ub_mut_v3.bed", "K119ub_consensus.bed", "K119ub_consensus_v3.bed"]]
       + [PI / f"K119ub_fullpeak_{k}.bed" for k in ["up", "down", "invariant"]],
       "other_marks": [EPI / f"{m}_{s}.bed" for m in ["K27me3", "K27ac", "K4me3", "ATAC"] for s in ["mut", "consensus"]],
       "ring1b": [EPI / "adult_mut_Ring1B.bed", EPI / "adult_consensus_Ring1B.bed"]}
# Note (found on the first run, see log): heldout_density.EXCL does NOT include K119ub_ctrl_v3.bed or
# adult_ctrl_Ring1B.bed, so the three families above partition EXCL exactly; there is no ctrl_extra family.
z = np.load(H.LABELS)
sizes = {f"chr{i}": z[f"lab_chr{i}"].size for i in range(1, 20)}


def near(files):
    beds = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], dtype={0: str}, comment="#") for p in files])
    out, w = {}, H.FLANK // H.BIN
    for ch, nb in sizes.items():
        d = beds[beds.chrom == ch]
        diff = np.zeros(nb + 1, dtype=np.int64)
        np.add.at(diff, np.clip(d.start.to_numpy(np.int64) // H.BIN - w, 0, nb), 1)
        np.add.at(diff, np.clip((d.end.to_numpy(np.int64) - 1) // H.BIN + 1 + w, 0, nb), -1)
        out[ch] = np.cumsum(diff[:nb]) > 0
    return out


def main():
    missing = set(map(str, H.EXCL)) ^ set(map(str, sum(FAM.values(), [])))
    if missing:
        raise SystemExit(f"family lists do not partition heldout_density.EXCL: {missing}")
    nm_all, ovl = H.near_mask()
    qw = H.load(LT, "quietwin", nm_all, ovl)
    me3 = H.load(LT, "me3late", nm_all, ovl)
    for f, files in FAM.items():
        nm = near(files)
        b0 = (qw.start // H.BIN).astype(int).to_numpy(); b1 = ((qw.end - 1) // H.BIN + 1).astype(int).to_numpy()
        qw[f"near_{f}"] = [nm[c][x:y].any() for c, x, y in zip(qw.chrom, b0, b1)]
    fams = list(FAM)
    if not (qw[[f"near_{f}" for f in fams]].any(axis=1) == qw.near_any).all():
        raise SystemExit("family union does not reproduce near_any")
    groups = {"all": qw, "kept_strict5": qw[~qw.near_any],
              "removed_by_ub_outcome_only": qw[qw.near_ub_outcome & ~qw[[f"near_{f}" for f in fams if f != "ub_outcome"]].any(axis=1)],
              "removed_by_ub_outcome_any": qw[qw.near_ub_outcome],
              "removed_not_by_ub_outcome": qw[qw.near_any & ~qw.near_ub_outcome],
              "removed_by_other_marks_or_ring1b_not_ub": qw[(qw.near_other_marks | qw.near_ring1b) & ~qw.near_ub_outcome]}
    rows = []
    for sel in itertools.combinations(H.DATES, 2):
        ev = [d for d in H.DATES if d not in sel]
        for g, d in groups.items():
            rows.append(dict(selection_dates="+".join(sel), group=g, n=len(d),
                             ros=float(np.mean([np.log2(d[H.DATES[x][1]].mean(axis=1).sum() / d[H.DATES[x][0]].mean(axis=1).sum()) for x in ev]))))
    gd = pd.DataFrame(rows)
    gs = gd.groupby("group").agg(n=("n", "first"), ros=("ros", "mean"), ros_min=("ros", "min"), ros_max=("ros", "max")).reset_index()
    print(gs.round(3).to_string(index=False))
    gs.to_csv(OUT / "c15_strict_family_groups.tsv", sep="\t", index=False)
    # matched-decile comparison with a filter that drops the ub_outcome family only from the exclusion list
    flt = {"quiet_strict5(original)": qw[~qw.near_any],
           "quiet_strict_without_ub_outcome_sets": qw[~(qw.near_other_marks | qw.near_ring1b)],
           "quiet_all": qw}
    res = []
    for sel in itertools.combinations(H.DATES, 2):
        ev = [d for d in H.DATES if d not in sel]
        sel_ctrl = [l for d in sel for l in H.DATES[d][0]]
        for qn, q in flt.items():
            p = pd.concat([me3.assign(grp="me3"), q.assign(grp="quiet")], ignore_index=True)
            p["dens"] = p[sel_ctrl].mean(axis=1) / p.nb
            p = p[p.dens > 0]
            p["dec"] = pd.qcut(p.dens.rank(method="first"), 10, labels=False) + 1
            for i, g in p.groupby("dec"):
                r = {"filter": qn, "selection_dates": "+".join(sel), "decile": i}
                for k, gg in g.groupby("grp"):
                    r[f"n_{k}"] = len(gg)
                    r[f"ros_{k}"] = float(np.mean([np.log2(gg[H.DATES[x][1]].mean(axis=1).sum() / gg[H.DATES[x][0]].mean(axis=1).sum()) for x in ev]))
                res.append(r)
    o = pd.DataFrame(res)
    o["diff"] = o.ros_me3 - o.ros_quiet
    ok = o[(o.n_me3 >= 100) & (o.n_quiet >= 100)]
    s = ok.groupby(["filter", "decile"]).agg(n_splits=("diff", "size"), n_quiet=("n_quiet", "mean"), ros_quiet=("ros_quiet", "mean"),
                                             diff=("diff", "mean"), diff_min=("diff", "min"), diff_max=("diff", "max")).reset_index()
    pd.set_option("display.width", 250)
    print(s.round(3).to_string(index=False))
    s.to_csv(OUT / "c15_strict_family_matched.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
