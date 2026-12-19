# research/investigations/ub_composition/specific/code/down_peaks.py
"""Task part 6: how large is the H2AK119ub decrease at DiffBind 'down' peaks once selection is removed?

(a) In-sample: set excess of each DiffBind set (down/up/invariant) on each date against each reference.
    DiffBind selected these peaks using all four dates, so every date's value carries selection bias.
(b) Honest analogue: within the full DiffBind consensus (up + down + invariant full peaks; Cre-excluded,
    T >= tmin), select the most negative tail with the same size as the down set (and the most positive
    tail with the same size as the up set) on two dates and measure the set excess on the other two; all
    6 splits. Compared with the primary quiet-window null (T-matched) and the binomial null, with the
    overlap of the held-out selection with DiffBind membership.
Uses specific.py v2 tables: results/peaks_ubconsensus.tsv.gz and scratch null_v2_ub_* tables.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import specific as S  # noqa: E402

RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")


def main():
    G = S.Genome()
    ub = pd.read_csv(RES / "peaks_ubconsensus.tsv.gz", sep="\t")
    rows = []
    for ref in S.REFS:
        for setname in ("down", "up", "invariant"):
            t = ub[(ub.set == setname) & ~ub.cre]
            t = t[~np.isnan(S.offs(t, ref)).any(1)]
            M, C = S.mc(t)
            O = S.offs(t, ref)
            for i, d in enumerate(S.DATES):
                rows.append(dict(ref=ref, set=setname, n=len(t), date=d,
                                 set_excess=S.set_excess(G, M, C, O, np.ones(len(t)), i)))
    pd.DataFrame(rows).to_csv(RES / "diffbind_insample_excess.tsv", sep="\t", index=False)

    rows = []
    for tmin in (10.0, 25.0):
        for ref in S.REFS:
            keep = (ub["T"] >= tmin) & ~ub.cre & ~np.isnan(S.offs(ub, ref)).any(1)
            P = ub[keep].reset_index(drop=True)
            pid = np.flatnonzero(keep.to_numpy())
            down, up = (P.set == "down").to_numpy(), (P.set == "up").to_numpy()
            fdown, fup = down.mean(), up.mean()
            Np = pd.read_csv(S.SCRATCH / f"null_v2_ub_{S.NULL_SPACE[ref]}_primary.tsv.gz", sep="\t")
            Np = Np[Np.peak.isin(pid) & (Np["T"] >= tmin)]
            Np = Np[~np.isnan(S.offs(Np, ref)).any(1)].reset_index(drop=True)
            wn = S.strata_weights(P["T"].to_numpy(), Np["T"].to_numpy())[0]
            Nb = pd.concat([S.binomial_table(G, ub, ref, seed=7000 + r) for r in range(5)], ignore_index=True)
            Nb = Nb[Nb.peak.isin(pid)].reset_index(drop=True)
            base = dict(tmin=tmin, n_universe=len(P), n_down=int(down.sum()), n_up=int(up.sum()))
            for rank in ("raw", "z"):
                for direction, frac, member in (("loss", fdown, down), ("gain", fup, up)):
                    for null, t, w, mem in (("peaks", P, np.ones(len(P)), member), ("primary_Tmatched", Np, wn, None),
                                            ("binomial", Nb, np.ones(len(Nb)), None)):
                        for r in S.heldout(G, t, w, ref, rank, dict(base, null=null), tails=[frac], member=mem):
                            if r["direction"] == direction:
                                rows.append(r)
            S.log("done", tmin, ref)
    pd.DataFrame(rows).to_csv(RES / "diffbind_heldout_sized.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
