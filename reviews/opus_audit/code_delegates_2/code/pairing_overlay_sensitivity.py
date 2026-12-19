# research/reviews/opus_audit/code_delegates_2/code/pairing_overlay_sensitivity.py
"""Two sensitivities of the other_assays signal-to-noise diagnostic (adj), from the independent recount.

1. Overlay territory basis. other_assays computes ov_up / ov_down shares with numerators that include
   fragments whose midpoint falls in an 'unreadable' bin inside a DiffBind peak, and territory that includes
   unreadable overlay bins, while class shares, class x overlay cells and Hox are readable-only. Here adj for
   ov_up / ov_down is recomputed on a readable-only basis (sum of the seven readable class cells).
2. Pairing. adj is nonlinear in shares, so per-pair values, their mean and 'n of 4 negative' depend on which
   control is paired with which mutant within a date. All within-date pairings are enumerated for RING1B
   (260810: 3 ctrl x 3 mut -> 6 pairings; 260430 fixed), adult H3K27me3 (2025-04-01: 2 pairings), P12 assays
   (2 dates x 2 pairings) and the adult H2AK119ub reference (2024-07-25 and 2025-05-14: 2 pairings each).
Inputs: results/recount_cells.tsv and results/recount_territory.tsv (this folder). Territory-shaped background.
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2")
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OV = ["none", "up", "down", "invariant"]
TARGETS = ["me3_only", "bivalent", "active", "ov_up", "ov_down", "ov_up_readable", "ov_down_readable", "hox",
           "me3_only__down", "me3_only__up", "bivalent__down"]


def build():
    C = pd.read_csv(HERE / "results/recount_cells.tsv", sep="\t", dtype={"pair": str, "date": str})
    T = pd.read_csv(HERE / "results/recount_territory.tsv", sep="\t")
    rb = T.readable_bins.iloc[0]
    tb = {f"{r['class']}__{r.overlay}": r.bins for _, r in T.iterrows()}
    t = {k: tb[k] / rb for k in tb}
    for c in CLS7:
        t[c] = sum(t[f"{c}__{o}"] for o in OV)
    t["quiet"] = t["quiet_inter"] + t["quiet_genic"]
    for o in OV[1:]:
        t[f"ov_{o}"] = sum(tb[f"{c}__{o}"] for c in CLS7 + ["unreadable"]) / rb  # original basis
        t[f"ov_{o}_readable"] = sum(tb[f"{c}__{o}"] for c in CLS7) / rb          # readable-only basis
    t["hox"] = T.hox_readable_bins.iloc[0] / rb
    tot = sum(C[f"n_{c}__{o}"] for c in CLS7 for o in OV)
    S = pd.DataFrame({f"{c}__{o}": C[f"n_{c}__{o}"] / tot for c in CLS7 for o in OV})
    for c in CLS7:
        S[c] = sum(S[f"{c}__{o}"] for o in OV)
    S["quiet"] = S.quiet_inter + S.quiet_genic
    for o in OV[1:]:
        S[f"ov_{o}"] = sum(C[f"n_{c}__{o}"] for c in CLS7 + ["unreadable"]) / tot
        S[f"ov_{o}_readable"] = sum(C[f"n_{c}__{o}"] for c in CLS7) / tot
    S["hox"] = C.n_hox / tot
    S = pd.concat([C[["assay", "sample", "genotype", "date", "pair"]], S], axis=1)
    return S, t


def adj(c, m, t, k):
    Rq = (m["quiet"] - t["quiet"]) / (c["quiet"] - t["quiet"])
    R = (m[k] - t[k]) / (c[k] - t[k])
    e = c[k] / t[k]
    return (np.log2(R / Rq) if R > 0 and Rq > 0 else np.nan), e, np.log2(m[k] / c[k])


def pairings(sub):
    """All assignments of controls to mutants within each date; returns list of lists of (ctrl_row, mut_row)."""
    per_date = []
    for d, g in sub.groupby("date"):
        cs = g[g.genotype == "ctrl"].to_dict("records")
        ms = g[g.genotype == "mut"].to_dict("records")
        assert len(cs) == len(ms), (d, len(cs), len(ms))
        per_date.append([list(zip(cs, perm)) for perm in itertools.permutations(ms)])
    return [sum(combo, []) for combo in itertools.product(*per_date)]


def main():
    S, t = build()
    out_basis, out_pair = [], []
    for a, sub in S.groupby("assay"):
        allp = pairings(sub)
        for pi, plist in enumerate(allp):
            label = ";".join(f"{c['sample']}~{m['sample']}" for c, m in plist)
            original = all(c["pair"] == m["pair"] for c, m in plist)
            for k in TARGETS:
                vals = [adj(c, m, t, k) for c, m in plist]
                a_ = np.array([v[0] for v in vals]); e_ = np.array([v[1] for v in vals]); r_ = np.array([v[2] for v in vals])
                ok = e_ >= 1.5
                out_pair.append(dict(assay=a, pairing=pi, original_pairing=original, pairs=label, quantity=k,
                                     adj_mean=np.nanmean(np.where(ok, a_, np.nan)) if ok.any() else np.nan,
                                     adj_n_neg=int((a_[ok] < 0).sum()), adj_n=int(ok.sum()),
                                     adj_values=",".join(f"{x:+.3f}" for x in a_),
                                     raw_mean=r_.mean(), raw_n_neg=int((r_ < 0).sum()), n=len(r_)))
    P = pd.DataFrame(out_pair)
    P.to_csv(HERE / "results/pairing_sensitivity.tsv", sep="\t", index=False, float_format="%.5g")
    # Summaries
    pd.set_option("display.width", 250)
    summ = (P.groupby(["assay", "quantity"])
            .apply(lambda g: pd.Series(dict(
                n_pairings=len(g),
                original_adj=g[g.original_pairing].adj_mean.iloc[0],
                original_neg=f"{g[g.original_pairing].adj_n_neg.iloc[0]}/{g[g.original_pairing].adj_n.iloc[0]}",
                adj_min=g.adj_mean.min(), adj_max=g.adj_mean.max(),
                neg_counts=",".join(sorted(set(f"{x}/{y}" for x, y in zip(g.adj_n_neg, g.adj_n)))),
                original_raw=g[g.original_pairing].raw_mean.iloc[0],
                raw_neg_counts=",".join(sorted(set(f"{x}/{y}" for x, y in zip(g.raw_n_neg, g.n))))
            )), include_groups=False).reset_index())
    summ.to_csv(HERE / "results/pairing_sensitivity_summary.tsv", sep="\t", index=False, float_format="%.4g")
    print(summ.round(3).to_string(index=False))
    # Overlay basis: original-pairing comparison only
    o = P[P.original_pairing & P.quantity.isin(["ov_up", "ov_up_readable", "ov_down", "ov_down_readable"])]
    print("\nOverlay basis (original pairing): mixed vs readable-only")
    print(o[["assay", "quantity", "adj_mean", "adj_values", "raw_mean"]].round(4).to_string(index=False))
    for k in ["ov_up", "ov_down"]:
        print(k, "territory mixed", round(t[k], 6), "readable-only", round(t[k + "_readable"], 6))


if __name__ == "__main__":
    main()
