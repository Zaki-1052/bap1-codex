# research/investigations/ub_composition/code/summarize.py
"""Summarize class shares per library and mutant/control log2 share ratios within collection date.

For each class c and library l: share[l, c] = n_c / sum over readable classes.
Within each collection date, the genotype effect is mean_log2(share_mut) - mean_log2(share_ctrl)
(geometric means across same-date libraries). Dates are the experimental pairing units.
The key contrast is (me3_only - quiet) where quiet = quiet_inter + quiet_genic.
"""
import sys
import numpy as np
import pandas as pd

READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
GROUPS = READABLE + ["quiet", "outside_peaks", "ov_up", "ov_down", "ov_invariant"]


def shares(df):
    out = df.copy()
    tot = df[[f"n_{c}" for c in READABLE]].sum(axis=1)
    out["readable_total"] = tot
    for c in READABLE:
        out[f"s_{c}"] = df[f"n_{c}"] / tot
    out["s_quiet"] = out.s_quiet_inter + out.s_quiet_genic
    out["s_outside_peaks"] = out.s_quiet + out.s_flank
    for k in ["up", "down", "invariant"]:
        out[f"s_ov_{k}"] = df[f"n_ov_{k}"] / tot
    return out


def date_effects(s):
    rows = []
    for d, sub in s.groupby("date"):
        if set(sub.genotype) != {"ctrl", "mut"}:
            continue
        r = {"date": d, "n_ctrl": int((sub.genotype == "ctrl").sum()), "n_mut": int((sub.genotype == "mut").sum())}
        for g in GROUPS:
            lm = np.log2(sub.loc[sub.genotype == "mut", f"s_{g}"]).mean()
            lc = np.log2(sub.loc[sub.genotype == "ctrl", f"s_{g}"]).mean()
            r[g] = lm - lc
        rows.append(r)
    return pd.DataFrame(rows)


def main(paths):
    allrows = []
    for p in paths:
        mark = p.split("counts_")[1].replace(".tsv", "")
        df = pd.read_csv(p, sep="\t", dtype={"date": str})
        terr = pd.read_csv(p.replace(".tsv", "_territory.tsv"), sep="\t", header=None, index_col=0)[1]
        tread = sum(terr[f"bp_{c}"] for c in READABLE)
        s = shares(df)
        print(f"\n=== {mark}: libraries {len(s)}; unique q30 fragments {int(s.n_unique.min())}-{int(s.n_unique.max())}")
        cols = [f"s_{g}" for g in GROUPS]
        print("territory share:", {c: round(terr[f'bp_{c}'] / tread, 4) for c in READABLE},
              {k: round(terr[f'bp_ov_{k}'] / tread, 4) for k in ['up', 'down', 'invariant']})
        print(s[["public_name", "date"] + cols].round(4).to_string(index=False))
        e = date_effects(s)
        print("log2 mut/ctrl share by date:")
        print(e.round(3).to_string(index=False))
        m = e[GROUPS].mean()
        print("mean over dates:", m.round(3).to_dict())
        contrast = e["me3_only"] - e["quiet"]
        print("me3_only minus quiet by date:", contrast.round(3).tolist(), "mean", round(contrast.mean(), 3))
        s.insert(0, "mark", mark)
        e.insert(0, "mark", mark)
        allrows.append((s, e))
    pd.concat([a for a, _ in allrows]).to_csv("results/library_shares.tsv", sep="\t", index=False)
    pd.concat([b for _, b in allrows]).to_csv("results/date_effects.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main(sys.argv[1:])
