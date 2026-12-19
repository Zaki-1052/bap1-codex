# research/investigations/ub_composition/other_assays/code/summarize_other.py
"""Class shares and mutant/control log2 share ratios for the other assays.

Share definitions follow ../../code/summarize.py: share[l, c] = n_c / sum over the seven readable
classes; quiet = quiet_inter + quiet_genic; overlays are divided by the same readable total.
Two pairing units are reported:
  date  : geometric mean over same-date libraries, as in the reference H2AK119ub summary;
  pair  : the numbered (or index-adjacent) control/mutant pair within a date.
Contrasts X_minus_quiet = effect(X) - effect(quiet) are computed within each unit.
Inputs: results/counts_*.tsv written by counts.py. Outputs to results/ in this folder only.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
GROUPS = READABLE + ["quiet", "outside_peaks", "bound", "ov_up", "ov_down", "ov_invariant"]
CONTRASTS = ["me3_only", "bivalent", "active", "ub_other", "flank", "ov_down", "ov_up", "ov_invariant",
             "quiet_inter", "quiet_genic"]
TERR = Path("/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate_territory.tsv")


def shares(df, prefix=""):
    out = df.copy()
    tot = df[[f"{prefix}n_{c}" for c in READABLE]].sum(axis=1)
    out["readable_total"] = tot
    for c in READABLE:
        out[f"s_{c}"] = df[f"{prefix}n_{c}"] / tot
    out["s_quiet"] = out.s_quiet_inter + out.s_quiet_genic
    out["s_outside_peaks"] = out.s_quiet + out.s_flank
    out["s_bound"] = out.s_ub_other + out.s_active + out.s_bivalent + out.s_me3_only
    for k in ["up", "down", "invariant"]:
        out[f"s_ov_{k}"] = df[f"{prefix}n_ov_{k}"] / tot
    return out


def effects(s, unit):
    rows = []
    for u, sub in s.groupby(unit):
        if set(sub.genotype) != {"ctrl", "mut"}:
            continue
        r = {"unit_type": unit, "unit": u, "n_ctrl": int((sub.genotype == "ctrl").sum()),
             "n_mut": int((sub.genotype == "mut").sum())}
        for g in GROUPS:
            r[g] = (np.log2(sub.loc[sub.genotype == "mut", f"s_{g}"]).mean()
                    - np.log2(sub.loc[sub.genotype == "ctrl", f"s_{g}"]).mean())
        for c in CONTRASTS:
            r[f"{c}_minus_quiet"] = r[c] - r["quiet"]
        r["me3_only_minus_active"] = r["me3_only"] - r["active"]
        r["me3_only_minus_ub_other"] = r["me3_only"] - r["ub_other"]
        rows.append(r)
    return pd.DataFrame(rows)


def enrichment(s, terr):
    tread = sum(terr[f"bp_{c}"] for c in READABLE)
    t = {c: terr[f"bp_{c}"] / tread for c in READABLE}
    t["quiet"] = t["quiet_inter"] + t["quiet_genic"]
    for k in ["up", "down", "invariant"]:
        t[f"ov_{k}"] = terr[f"bp_ov_{k}"] / tread
    out = s[["assay", "route", "dedup", "sample", "genotype", "date", "pair"]].copy()
    for c in READABLE + ["quiet", "ov_up", "ov_down", "ov_invariant"]:
        out[f"e_{c}"] = s[f"s_{c}"] / t[c]
    return out, t


def main(paths):
    terr = pd.read_csv(TERR, sep="\t", header=None, index_col=0)[1]
    all_s, all_e, all_enr = [], [], []
    for p in paths:
        df = pd.read_csv(p, sep="\t", dtype={"date": str, "pair": str})
        for dedup, prefix in [("unique", ""), ("with_duplicates", "dup_")]:
            s = shares(df, prefix)
            s["dedup"] = dedup
            for unit in ["date", "pair"]:
                e = effects(s, unit)
                e.insert(0, "dedup", dedup)
                e.insert(0, "route", df.route.iloc[0])
                e.insert(0, "assay", df.assay.iloc[0])
                all_e.append(e)
            enr, t = enrichment(s, terr)
            all_s.append(s)
            all_enr.append(enr)
    S = pd.concat(all_s, ignore_index=True)
    E = pd.concat(all_e, ignore_index=True)
    EN = pd.concat(all_enr, ignore_index=True)
    keep = ["assay", "route", "dedup", "sample", "genotype", "date", "pair", "n_q30", "n_unique", "readable_total"] + \
           [f"s_{g}" for g in GROUPS]
    S[keep].to_csv(HERE / "results/library_shares.tsv", sep="\t", index=False, float_format="%.6g")
    E.to_csv(HERE / "results/unit_effects.tsv", sep="\t", index=False, float_format="%.6g")
    EN.to_csv(HERE / "results/library_enrichment.tsv", sep="\t", index=False, float_format="%.6g")
    # Compact means over units
    cols = GROUPS + [f"{c}_minus_quiet" for c in CONTRASTS] + ["me3_only_minus_active", "me3_only_minus_ub_other"]
    rows = []
    for (a, r, d, u), sub in E.groupby(["assay", "route", "dedup", "unit_type"]):
        m = {"assay": a, "route": r, "dedup": d, "unit_type": u, "n_units": len(sub)}
        for c in cols:
            v = sub[c].to_numpy()
            m[c] = v.mean()
            m[f"{c}__min"] = v.min()
            m[f"{c}__max"] = v.max()
            m[f"{c}__n_neg"] = int((v < 0).sum())
        rows.append(m)
    M = pd.DataFrame(rows)
    M.to_csv(HERE / "results/mean_effects.tsv", sep="\t", index=False, float_format="%.6g")
    pd.Series(t).to_csv(HERE / "results/territory_shares.tsv", sep="\t", header=False, float_format="%.6g")
    show = ["quiet_inter", "quiet_genic", "quiet", "flank", "ub_other", "active", "bivalent", "me3_only",
            "ov_up", "ov_down", "me3_only_minus_quiet", "active_minus_quiet", "ub_other_minus_quiet",
            "bivalent_minus_quiet", "ov_down_minus_quiet"]
    pd.set_option("display.width", 250)
    for (a, r, d), sub in E.groupby(["assay", "route", "dedup"]):
        print(f"\n=== {a} | route={r} | {d}")
        print(sub[["unit_type", "unit", "n_ctrl", "n_mut"] + show].round(3).to_string(index=False))
        mm = M[(M.assay == a) & (M.route == r) & (M.dedup == d)]
        print(mm[["unit_type", "n_units"] + show].round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1:])
