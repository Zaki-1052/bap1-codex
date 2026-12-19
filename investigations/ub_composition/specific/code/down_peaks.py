# research/investigations/ub_composition/specific/code/down_peaks.py
"""Task part 6: how large is the H2AK119ub decrease at DiffBind 'down' peaks once selection is removed?

(a) In-sample: pooled excess of the DiffBind down set on each date. DiffBind selected these peaks using
    all four dates, so every date's value carries selection bias.
(b) Honest analogue: in the full DiffBind consensus (up + down + invariant full peaks), select the most
    negative tail of the same size as the down set (and the most positive tail of the same size as the
    up set) on two dates, measure the pooled excess on the other two; all 6 splits. Compare with the
    primary quiet-window null (T-matched) and the binomial null, and report overlap of the held-out
    selection with DiffBind membership.
Reuses the tables written by specific.py (peaks_ubconsensus.tsv.gz and scratch null tables).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import specific as S  # noqa: E402

RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")


def heldout_fixed(G, t, w, ref, frac, direction, rank, member=None):
    M, C = S.mc(t)
    E = S.excess(G, M, C, ref)
    rows = []
    for sel, held in S.splits():
        Sx = S.selection_stat(E, M, C, sel, rank)
        q = frac if direction == "loss" else 1 - frac
        thr = S.wquantile(Sx, w, q)
        s = Sx <= thr if direction == "loss" else Sx >= thr
        he = [S.set_excess(G, M[s], C[s], w[s], d, ref) for d in held]
        r = dict(sel="+".join(S.DATES[i] for i in sel), held="+".join(S.DATES[i] for i in held), frac=frac,
                 direction=direction, rank=rank, n_selected=int(s.sum()),
                 insample_set_excess=float(np.mean([S.set_excess(G, M[s], C[s], w[s], d, ref) for d in sel])),
                 held_excess_date1=he[0], held_excess_date2=he[1], held_set_excess=float(np.mean(he)),
                 held_median_peak_excess=float(S.wmedian(E[s][:, list(held)].mean(1), w[s])),
                 ctrl_frag_share_held=float((w[s][:, None] * C[s][:, list(held)]).sum() /
                                            (w[:, None] * C[:, list(held)]).sum()))
        if member is not None:
            r["n_in_diffbind_set"] = int((s & member).sum())
            r["precision_vs_diffbind"] = float((s & member).sum() / s.sum())
            r["recall_of_diffbind"] = float((s & member).sum() / member.sum())
        rows.append(r)
    return rows


def main():
    G = S.Genome()
    ub = pd.read_csv(RES / "peaks_ubconsensus.tsv.gz", sep="\t")
    out = []
    # (a) in-sample per-date excess of each DiffBind set (pooled), Cre-excluded
    for ref in S.REFS:
        for setname in ("down", "up", "invariant"):
            t = ub[(ub.set == setname) & ~ub.cre]
            M, C = S.mc(t)
            for i, d in enumerate(S.DATES):
                out.append(dict(part="a_insample", ref=ref, set=setname, n=len(t), date=d,
                                set_excess=S.set_excess(G, M, C, np.ones(len(t)), i, ref)))
    pd.DataFrame(out).to_csv(RES / "diffbind_insample_excess.tsv", sep="\t", index=False)

    rows = []
    for tmin in (10.0, 25.0):
        keep = (ub["T"] >= tmin) & ~ub.cre
        P = ub[keep].reset_index(drop=True)
        pid = np.flatnonzero(keep.to_numpy())
        down = (P.set == "down").to_numpy()
        up = (P.set == "up").to_numpy()
        fdown = down.mean()
        fup = up.mean()
        for ref in S.REFS:
            Np = pd.read_csv(f"/data2/codex/work/scratch/opus/specific/null_ub_{ref}_primary.tsv.gz", sep="\t")
            Np = Np[Np.peak.isin(pid) & (Np["T"] >= tmin) & ~Np.cre].reset_index(drop=True)
            wn = S.strata_weights(P["T"].to_numpy(), Np["T"].to_numpy())[0]
            Nb = pd.concat([S.binomial_table(G, ub, ref, seed=7000 + r) for r in range(5)], ignore_index=True)
            Nb = Nb[Nb.peak.isin(pid)].reset_index(drop=True)
            for direction, frac, member in (("loss", fdown, down), ("gain", fup, up)):
                for rank in ("raw", "z"):
                    base = dict(tmin=tmin, ref=ref, n_universe=len(P), n_diffbind_set=int(member.sum()))
                    for r in heldout_fixed(G, P, np.ones(len(P)), ref, frac, direction, rank, member):
                        rows.append(dict(base, null="peaks", **r))
                    for r in heldout_fixed(G, Np, wn, ref, frac, direction, rank):
                        rows.append(dict(base, null="primary_Tmatched", **r))
                    for r in heldout_fixed(G, Nb, np.ones(len(Nb)), ref, frac, direction, rank):
                        rows.append(dict(base, null="binomial", **r))
            S.log("done", tmin, ref)
    pd.DataFrame(rows).to_csv(RES / "diffbind_heldout_sized.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
