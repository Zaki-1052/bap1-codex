# research/reviews/opus_audit/code_delegates_1/code/c9_specific_tfilter_heldout.py
"""Audit check C9 (specific.py analyse/heldout): the abundance filter T>=10 and the T-decile weights for the
null use T averaged over ALL four dates, including the two held-out dates. T is genotype-symmetric, so this
should be nearly ancillary; here it is tested directly for the headline cell (me3_no_active, q01 and q0
references, raw rank, 5/10/20% loss tails, cre_excluded) by recomputing T from the two selection dates only
for both domains and quiet-window nulls. Reports domains-minus-quiet (T-matched primary null) per split
under both T definitions. Uses specific.py functions unchanged; read-only."""
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np, pandas as pd
sys.path.insert(0, "/data2/codex/research/investigations/ub_composition/specific/code")
import specific as S  # noqa: E402
RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/results")
sh = pd.read_csv(RES / "date_shifts.tsv", sep="\t")
G = SimpleNamespace(Nm=sh.N_mut.to_numpy(float), Nc=sh.N_ctrl.to_numpy(float))
G.p = 1.0 / ((G.Nm + G.Nc) / 2)
pk = pd.read_csv(RES / "peaks_me3.tsv.gz", sep="\t", low_memory=False)


def T_sel(t, sel):
    M, C = S.mc(t)
    return (1e7 * np.concatenate([M[:, sel] / G.Nm[sel], C[:, sel] / G.Nc[sel]], 1)).mean(1)


rows = []
for ref in ("q01", "q0"):
    Nall = pd.read_csv(S.SCRATCH / f"null_v2_me3_{S.NULL_SPACE[ref]}_primary.tsv.gz", sep="\t")
    base = (~pk.active_overlap.to_numpy()) & ~pk.cre.to_numpy() & ~np.isnan(S.offs(pk, ref)).any(1)
    for sel, held in S.splits():
        sel = list(sel)
        for tdef in ("all_dates(original)", "selection_dates_only"):
            Tp = pk["T"].to_numpy() if tdef.startswith("all") else T_sel(pk, sel)
            keep = base & (Tp >= 10)
            P = pk[keep].reset_index(drop=True); TpP = Tp[keep]
            pid = np.flatnonzero(keep)
            N = Nall[Nall.peak.isin(pid)].copy()
            Tn = N["T"].to_numpy() if tdef.startswith("all") else T_sel(N, sel)
            N = N[(Tn >= 10)]; Tn = Tn[Tn >= 10]
            ok = ~np.isnan(S.offs(N, ref)).any(1)
            N = N[ok].reset_index(drop=True); Tn = Tn[ok]
            wn = S.strata_weights(TpP, Tn)[0]
            for name, t, w in (("peaks", P, np.ones(len(P))), ("quiet", N, wn)):
                for r in S.heldout(G, t, w, ref, "raw", {}, tails=[0.05, 0.10, 0.20]):
                    if r["sel"] != "+".join(S.DATES[i] for i in sel) or r["direction"] != "loss":
                        continue
                    rows.append(dict(ref=ref, T_definition=tdef, set=name, sel=r["sel"], tail=r["tail"],
                                     n_peaks=len(P), held=r["held_set_excess"]))
r = pd.DataFrame(rows)
w = r.pivot_table(index=["ref", "T_definition", "sel", "tail", "n_peaks"], columns="set", values="held").reset_index()
w["diff"] = w.peaks - w.quiet
w.to_csv(OUT / "c9_tfilter_heldout.tsv", sep="\t", index=False)
s = w.groupby(["ref", "T_definition", "tail"]).agg(n_peaks=("n_peaks", "mean"), peaks=("peaks", "mean"), quiet=("quiet", "mean"),
                                                 diff=("diff", "mean"), diff_min=("diff", "min"), diff_max=("diff", "max")).reset_index()
s.to_csv(OUT / "c9_tfilter_heldout_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(s.round(3).to_string(index=False))
