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
    D = D[["assay", "route", "unit", "R_quiet", "adj_me3_only", "adj_active", "adj_bivalent", "adj_ub_other",
           "adj_ov_up", "adj_ov_down"]]
    E = E.merge(D, on=["assay", "route", "unit"], how="left")
    E["adj_hox"] = np.log2(E.R_hox / E.R_quiet)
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


if __name__ == "__main__":
    main()
