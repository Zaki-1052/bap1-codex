# research/reviews/opus_audit/code_delegates_1/code/c3_heldout_density_variants.py
"""Audit check C3 (lab_trace/heldout_density.py). Re-implements the held-out matched-density comparison
(late H3K27me3 peaks vs 2.75 kb quiet windows) and varies one thing at a time:
  scale    'fragcount' (original: coverage / n_unique) vs 'share' (coverage / readable coverage total)
  density  'per_bin' (original: mean selection-date control signal / bins in region) vs
           'per_readable_bp' (same numerator / non-N bases in region, from labels rf arrays)
  quiet    'all' (control-only exclusion), 'strict5' (original: also mutant, consensus, RING1B and
           DiffBind-tested peaks within 5 kb), 'strict_ctrlonly' (only the control-called extra sets:
           K119ub_ctrl_v3, adult_ctrl_Ring1B; no mutant, consensus or DiffBind-tested sets)
Also reports within-decile mean density by set (balance) and the held-out change of the quiet windows
that the strict filter removes only because of mutant/consensus/DiffBind sets.
Selection/evaluation date logic copied from the original (density from selection-date controls,
outcome = within-date log2 sum mut / sum ctrl on evaluation dates). Read-only on originals."""
import itertools, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, "/data2/codex/research/investigations/ub_composition/lab_trace/code")
import heldout_density as H  # noqa: E402  (near_mask, DATES, EXCL)

LT = Path("/data2/codex/research/investigations/ub_composition/lab_trace/results")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/results")
READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
LIBS = H.LIBS
cs = pd.read_csv(LT / "class_sums.tsv", sep="\t")
cov_tot = cs[cs.type == "frag_q30u"].set_index("lib")[READABLE].sum(axis=1)
cnt = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv", sep="\t")
cnt["lib"] = cnt.public_name.str.replace("H2AK119ubLate", "", regex=False)
n_unique = cnt.set_index("lib").n_unique

z = np.load(H.LABELS)
rfcum = {f"chr{i}": np.concatenate([[0.0], np.cumsum(z[f"rf_chr{i}"].astype(np.float64))]) for i in range(1, 20)}


def near_ctrl_only():
    """Like H.near_mask but only with the control-called extra sets (no mutant/consensus/DiffBind)."""
    sizes = {f"chr{i}": z[f"lab_chr{i}"].size for i in range(1, 20)}
    files = [H.EPI / "K119ub_ctrl_v3.bed", H.EPI / "adult_ctrl_Ring1B.bed"]
    beds = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                                  dtype={0: str}, comment="#") for p in files])
    out = {}
    w = H.FLANK // H.BIN
    for ch, nb in sizes.items():
        d = beds[beds.chrom == ch]
        diff = np.zeros(nb + 1, dtype=np.int64)
        np.add.at(diff, np.clip(d.start.to_numpy(np.int64) // H.BIN - w, 0, nb), 1)
        np.add.at(diff, np.clip((d.end.to_numpy(np.int64) - 1) // H.BIN + 1 + w, 0, nb), -1)
        out[ch] = np.cumsum(diff[:nb]) > 0
    return out


def load(s, near, nearc, ovl):
    d = H.load(LT, s, near, ovl)  # original loader: depth_q30u matrix (coverage / n_unique * 1e6)
    b0 = (d.start // H.BIN).astype(int).to_numpy(); b1 = ((d.end - 1) // H.BIN + 1).astype(int).to_numpy()
    d["near_ctrlonly"] = [nearc[c][x:y].any() for c, x, y in zip(d.chrom, b0, b1)]
    d["rbp"] = [(rfcum[c][min(y, rfcum[c].size - 1)] - rfcum[c][x]) * H.BIN for c, x, y in zip(d.chrom, b0, b1)]
    return d


def to_share(d):
    d = d.copy()
    # undo /n_unique*1e6 and apply /readable coverage total*1e6
    f = (n_unique[LIBS] / cov_tot[LIBS]).to_numpy()
    d[LIBS] = d[LIBS].to_numpy() * f
    return d


def run(sets, scale, dens_mode, comps):
    rows, bal = [], []
    for sel in itertools.combinations(H.DATES, 2):
        ev = [x for x in H.DATES if x not in sel]
        sel_ctrl = [l for x in sel for l in H.DATES[x][0]]
        for mname, qname in comps:
            parts = []
            for nm in (mname, qname):
                d = sets[nm].copy()
                if scale == "share":
                    d = to_share(d)
                denom = d.nb if dens_mode == "per_bin" else d.rbp / H.BIN
                d["dens"] = d[sel_ctrl].mean(axis=1) / denom
                d["grp"] = "me3" if nm.startswith("me3") else "quiet"
                parts.append(d)
            p = pd.concat(parts, ignore_index=True)
            p = p[(p.dens > 0) & np.isfinite(p.dens)]
            p["dec"] = pd.qcut(p.dens.rank(method="first"), 10, labels=False) + 1
            for i, g in p.groupby("dec"):
                r = {"scale": scale, "density": dens_mode, "selection_dates": "+".join(sel),
                     "comparison": f"{mname} vs {qname}", "decile": i}
                for k, gg in g.groupby("grp"):
                    r[f"n_{k}"] = len(gg)
                    r[f"mean_log2dens_{k}"] = float(np.log2(gg.dens).mean())
                    r[f"readable_frac_{k}"] = float((gg.rbp / (gg.nb * H.BIN)).mean())
                    r[f"ros_{k}"] = float(np.mean([np.log2(gg[H.DATES[x][1]].mean(axis=1).sum() / gg[H.DATES[x][0]].mean(axis=1).sum()) for x in ev]))
                rows.append(r)
    out = pd.DataFrame(rows)
    out["diff"] = out.ros_me3 - out.ros_quiet
    return out


def main():
    near, ovl = H.near_mask()
    nearc = near_ctrl_only()
    me3 = load("me3late", near, nearc, ovl)
    qw = load("quietwin", near, nearc, ovl)
    print("readable fraction (non-N bases / span): me3late mean %.3f median %.3f; quiet windows mean %.3f median %.3f"
          % ((me3.rbp / (me3.nb * 50)).mean(), (me3.rbp / (me3.nb * 50)).median(), (qw.rbp / (qw.nb * 50)).mean(), (qw.rbp / (qw.nb * 50)).median()), flush=True)
    sets = {"me3_all": me3, "quiet_all": qw, "quiet_strict5": qw[~qw.near_any],
            "quiet_strict_ctrlonly": qw[~qw.near_ctrlonly],
            "quiet_removed_by_outcome_sets": qw[qw.near_any & ~qw.near_ctrlonly]}
    print({k: len(v) for k, v in sets.items()}, flush=True)
    comps = [("me3_all", "quiet_all"), ("me3_all", "quiet_strict5"), ("me3_all", "quiet_strict_ctrlonly")]
    allr = []
    for scale in ("fragcount", "share"):
        for dm in ("per_bin", "per_readable_bp"):
            allr.append(run(sets, scale, dm, comps))
    r = pd.concat(allr, ignore_index=True)
    r.to_csv(OUT / "c3_heldout_density_variants.tsv", sep="\t", index=False)
    ok = r[(r.n_me3 >= 100) & (r.n_quiet >= 100)]
    s = ok.groupby(["scale", "density", "comparison", "decile"]).agg(
        n_splits=("diff", "size"), n_me3=("n_me3", "mean"), n_quiet=("n_quiet", "mean"),
        ros_me3=("ros_me3", "mean"), ros_quiet=("ros_quiet", "mean"), diff=("diff", "mean"),
        diff_min=("diff", "min"), diff_max=("diff", "max"),
        log2dens_me3_minus_quiet=("mean_log2dens_me3", "mean"), log2dens_q=("mean_log2dens_quiet", "mean"),
        rfrac_me3=("readable_frac_me3", "mean"), rfrac_q=("readable_frac_quiet", "mean")).reset_index()
    s["log2dens_me3_minus_quiet"] = s.log2dens_me3_minus_quiet - s.log2dens_q
    s = s.drop(columns="log2dens_q")
    s.to_csv(OUT / "c3_heldout_density_summary.tsv", sep="\t", index=False)
    pd.set_option("display.width", 300)
    print(s.round(3).to_string(index=False))
    # strict filter decomposition: held-out ratio of sums for windows removed only by outcome-informed sets,
    # versus kept windows, at all deciles (original fragcount/per_bin scale and share scale)
    dec = []
    for scale in ("fragcount", "share"):
        for sel in itertools.combinations(H.DATES, 2):
            ev = [x for x in H.DATES if x not in sel]
            sel_ctrl = [l for x in sel for l in H.DATES[x][0]]
            for nm in ("quiet_removed_by_outcome_sets", "quiet_strict5", "quiet_all"):
                d = sets[nm] if scale == "fragcount" else to_share(sets[nm])
                dec.append(dict(scale=scale, selection_dates="+".join(sel), set=nm, n=len(d),
                                ros=float(np.mean([np.log2(d[H.DATES[x][1]].mean(axis=1).sum() / d[H.DATES[x][0]].mean(axis=1).sum()) for x in ev]))))
    dd = pd.DataFrame(dec)
    dd.to_csv(OUT / "c3_strict_filter_decomposition.tsv", sep="\t", index=False)
    print(dd.groupby(["scale", "set"]).agg(n=("n", "first"), ros=("ros", "mean"), ros_min=("ros", "min"), ros_max=("ros", "max")).round(3).to_string())


if __name__ == "__main__":
    main()
