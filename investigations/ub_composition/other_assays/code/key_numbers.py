# research/investigations/ub_composition/other_assays/code/key_numbers.py
"""Assemble the headline table: per assay, pair-level log2 mutant/control share ratios and contrasts.

Reads results/unit_effects.tsv (summarize_other.py), results/snr_diagnostic.tsv (snr_diagnostic.py)
and results/hox_pair_effects.tsv (hox.py). The adult H2AK119ub reference row is recomputed read-only
from the primary's library_shares.tsv with the same numbered-pair definition.
Output: results/key_numbers.tsv (one row per assay x quantity: mean, min, max, n negative, n units).
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
REF = Path("/data2/codex/research/investigations/ub_composition/results/library_shares.tsv")
CL = ["quiet_inter", "quiet_genic", "quiet", "flank", "ub_other", "active", "bivalent", "me3_only", "ov_up", "ov_down"]


def ref_pairs():
    s = pd.read_csv(REF, sep="\t", dtype={"date": str})
    s = s[s["mark"] == "H2AK119ubLate"].copy()
    s["pair"] = s.date + "_p" + s.public_name.str[-1]
    rows = []
    for p, sub in s.groupby("pair"):
        c, m = sub[sub.genotype == "ctrl"].iloc[0], sub[sub.genotype == "mut"].iloc[0]
        rows.append({"assay": "H2AK119ub_adult_reference", "route": "pairs", "unit": p,
                     **{k: np.log2(m[f"s_{k}"] / c[f"s_{k}"]) for k in CL}})
    return pd.DataFrame(rows)


def main():
    E = pd.read_csv(HERE / "results/unit_effects.tsv", sep="\t")
    E = E[(E.unit_type == "pair") & (E.dedup == "unique")][["assay", "route", "unit"] + CL]
    E = pd.concat([E, ref_pairs()], ignore_index=True)
    E["me3_only_minus_quiet"] = E.me3_only - E.quiet
    E["me3_only_minus_quiet_inter"] = E.me3_only - E.quiet_inter
    E["me3_only_minus_quiet_genic"] = E.me3_only - E.quiet_genic
    E["quiet_genic_minus_quiet_inter"] = E.quiet_genic - E.quiet_inter
    E["me3_only_minus_active"] = E.me3_only - E.active
    E["ov_down_minus_quiet"] = E.ov_down - E.quiet
    H = pd.read_csv(HERE / "results/hox_pair_effects.tsv", sep="\t").rename(columns={"pair": "unit"})
    E = E.merge(H[["assay", "unit", "log2_share_ratio", "R_hox"]].assign(route="pairs"),
                on=["assay", "route", "unit"], how="left")
    E = E.rename(columns={"log2_share_ratio": "hox"})
    E["hox_minus_quiet"] = E.hox - E.quiet
    # Differences between bound classes. NOT background-free: a uniform loss of library enrichment lowers
    # the share of more-enriched classes more, so these contrasts follow control enrichment order. Use adj_* for that.
    for c in ["ub_other", "ov_up", "bivalent", "ov_down", "hox"]:
        E[f"{c}_minus_active"] = E[c] - E.active
    D = pd.read_csv(HERE / "results/snr_diagnostic.tsv", sep="\t")
    D = D[D.unit_type == "pair"].copy()
    D[["assay", "route"]] = D.assay.str.split("|", expand=True)
    adjc = ["me3_only", "active", "bivalent", "ub_other", "ov_up", "ov_down"]
    # Blank adj values where the class is not enriched >= 1.5x territory in that pair's control (see snr_diagnostic.py).
    for c in adjc:
        D.loc[D[f"unstable_{c}"].astype(str).str.lower().eq("true"), f"adj_{c}"] = np.nan
    D = D[["assay", "route", "unit", "R_quiet"] + [f"adj_{c}" for c in adjc]]
    E = E.merge(D, on=["assay", "route", "unit"], how="left")
    E["adj_hox"] = np.log2(E.R_hox / E.R_quiet)
    # Closure: the log2 change every other class would show if only the H3K27me3-only class changed.
    CO = pd.read_csv(HERE / "results/class_overlay_pair_effects.tsv", sep="\t").rename(columns={"pair": "unit"})
    E = E.merge(CO[["assay", "unit", "closure_me3_only"]].assign(route="pairs"), on=["assay", "route", "unit"], how="left")
    E["quiet_minus_closure"] = E.quiet - E.closure_me3_only
    E.to_csv(HERE / "results/pair_table.tsv", sep="\t", index=False, float_format="%.5g")
    qs = [c for c in E.columns if c not in ("assay", "route", "unit", "R_hox", "R_quiet")]
    rows = []
    for (a, r), sub in E.groupby(["assay", "route"]):
        for q in qs:
            v = sub[q].to_numpy(float)
            v = v[np.isfinite(v)]
            if v.size == 0:
                continue
            rows.append({"assay": a, "route": r, "quantity": q, "mean": v.mean(), "min": v.min(), "max": v.max(),
                         "n_negative": int((v < 0).sum()), "n_units": v.size})
    K = pd.DataFrame(rows)
    K.to_csv(HERE / "results/key_numbers.tsv", sep="\t", index=False, float_format="%.4g")
    pd.set_option("display.width", 200)
    piv = K[K.route == "pairs"].pivot(index="quantity", columns="assay", values="mean")
    print(piv.loc[[q for q in qs if q in piv.index]].round(3).to_string())
    extra_tables()


def extra_tables():
    """Share changes in percentage points, Hox by date, and the dilution-null check for the reference run."""
    s = pd.read_csv(HERE / "results/library_shares.tsv", sep="\t", dtype={"date": str})
    s = s[(s.dedup == "unique") & (s.route == "pairs")]
    ref = pd.read_csv(REF, sep="\t", dtype={"date": str})
    ref = ref[ref["mark"] == "H2AK119ubLate"].assign(assay="H2AK119ub_adult_reference")
    cls = ["quiet", "quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "ov_up", "ov_down"]
    rows = []
    for a, g in pd.concat([s, ref], ignore_index=True).groupby("assay"):
        for c in cls:
            sc, sm = g[g.genotype == "ctrl"][f"s_{c}"].mean(), g[g.genotype == "mut"][f"s_{c}"].mean()
            rows.append({"assay": a, "class": c, "ctrl_mean_share_pct": 100 * sc, "mut_mean_share_pct": 100 * sm,
                         "change_pct_points": 100 * (sm - sc)})
    pd.DataFrame(rows).to_csv(HERE / "results/share_change_pp.tsv", sep="\t", index=False, float_format="%.4g")
    h = pd.read_csv(HERE / "results/hox_library_shares.tsv", sep="\t")
    h["date"] = h.pair.str.split("_p").str[0]
    hd = [{"assay": a, "date": d, "n_ctrl": int((g.genotype == "ctrl").sum()), "n_mut": int((g.genotype == "mut").sum()),
           "hox_log2_share_ratio": np.log2(g[g.genotype == "mut"].s_hox).mean() - np.log2(g[g.genotype == "ctrl"].s_hox).mean()}
          for (a, d), g in h.groupby(["assay", "date"])]
    pd.DataFrame(hd).to_csv(HERE / "results/hox_date_effects.tsv", sep="\t", index=False, float_format="%.4g")
    # Dilution null: every non-gaining class scaled by lambda = 2^(mean quiet effect). Expected excess ratio
    # R_c = (lambda * s_ctrl - t) / (s_ctrl - t), compared with the observed mean R_c from snr_diagnostic.tsv.
    t = pd.read_csv(HERE / "results/territory_shares.tsv", sep="\t", header=None, index_col=0)[1].to_dict()
    D = pd.read_csv(HERE / "results/snr_diagnostic.tsv", sep="\t")
    D = D[(D.unit_type == "pair") & (D.assay == "H2AK119ub_adult_reference|pairs")]
    pairs = ref.assign(pair=ref.date + "_p" + ref.public_name.str[-1])
    lam = []
    for p, g in pairs.groupby("pair"):
        lam.append(g[g.genotype == "mut"].s_quiet.iloc[0] / g[g.genotype == "ctrl"].s_quiet.iloc[0])
    lam = float(np.exp(np.mean(np.log(lam))))
    out = []
    for c in ["quiet", "me3_only", "bivalent"]:
        sc = ref[ref.genotype == "ctrl"][f"s_{c}"].mean()
        out.append({"class": c, "lambda": lam, "expected_R_dilution": (lam * sc - t[c]) / (sc - t[c]),
                    "observed_mean_R": D[f"R_{c}"].mean()})
    pd.DataFrame(out).to_csv(HERE / "results/dilution_check.tsv", sep="\t", index=False, float_format="%.4g")
    print(pd.DataFrame(out).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
