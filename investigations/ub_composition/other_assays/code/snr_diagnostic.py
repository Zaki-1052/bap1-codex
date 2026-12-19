# research/investigations/ub_composition/other_assays/code/snr_diagnostic.py
"""Distinguish a library signal-to-noise change from class-specific redistribution.

Model (stated assumption, not established): each library's class share is a mixture
    s_c = (1 - f) * t_c + f * p_c
of a background spread over the readable genome in proportion to class territory t_c and a
specific-signal profile p_c. If mutant and control differ only in the signal fraction f, then the
excess share (s_c - t_c) scales by the same factor k = f_mut / f_ctrl in every class:
    R_c = (s_c,mut - t_c) / (s_c,ctrl - t_c) = k   for all c.
Classes with R_c below the others lose specific signal beyond a uniform signal-to-noise change;
classes above gain. We report R_c for each class and log2(R_c / R_quiet), i.e. the change relative to
the scaling implied by the quiet (background-dominated, depleted) class. Uniform territory background
is an approximation: real CUT&RUN background is biased toward accessible, GC-rich, mappable DNA.
The diagnostic is read only for classes enriched in controls (enrichment over territory e >= 1.5). Classes with
e < 1.5 are flagged 'unstable': near e = 1 the excess share is small relative to plausible errors in the
uniform-background assumption, and for depleted classes (e < 1) the sign of adj is inverted (a depleted class
moving toward territory gives R < 1). Raw log2 share ratios are the quantity to read for those classes.

The same diagnostic is applied, read-only, to the primary's adult H2AK119ub shares for comparison.
Under the alternative 'dilution' null (gains elsewhere take share), all non-gaining classes fall by
the same log2 amount, so quiet and me3_only move together; under the signal-to-noise null they move
in opposite directions. Both nulls are reported.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
REF = Path("/data2/codex/research/investigations/ub_composition/results/library_shares.tsv")
CLASSES = ["quiet", "quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only",
           "ov_up", "ov_down", "ov_invariant"]


def unit_ratios(s, t, assay, unit):
    rows = []
    for u, sub in s.groupby(unit):
        c, m = sub[sub.genotype == "ctrl"], sub[sub.genotype == "mut"]
        if len(c) == 0 or len(m) == 0:
            continue
        r = {"assay": assay, "unit_type": unit, "unit": u, "n_ctrl": len(c), "n_mut": len(m)}
        for k in CLASSES:
            sc, sm = c[f"s_{k}"].mean(), m[f"s_{k}"].mean()
            r[f"e_ctrl_{k}"] = sc / t[k]
            r[f"R_{k}"] = (sm - t[k]) / (sc - t[k])
            r[f"unstable_{k}"] = sc / t[k] < 1.5
        for k in CLASSES:
            r[f"adj_{k}"] = np.log2(r[f"R_{k}"] / r["R_quiet"]) if r[f"R_{k}"] > 0 and r["R_quiet"] > 0 else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def main():
    t = pd.read_csv(HERE / "results/territory_shares.tsv", sep="\t", header=None, index_col=0)[1].to_dict()
    s = pd.read_csv(HERE / "results/library_shares.tsv", sep="\t", dtype={"date": str, "pair": str})
    s = s[(s.dedup == "unique")]
    out = []
    for (a, route), sub in s.groupby(["assay", "route"]):
        for unit in ["date", "pair"]:
            out.append(unit_ratios(sub, t, f"{a}|{route}", unit))
    ref = pd.read_csv(REF, sep="\t", dtype={"date": str})
    ref = ref[ref["mark"] == "H2AK119ubLate"].copy()
    ref["pair"] = ref.date + "_p" + ref.public_name.str[-1]
    for unit in ["date", "pair"]:
        out.append(unit_ratios(ref, t, "H2AK119ub_adult_reference|pairs", unit))
    D = pd.concat(out, ignore_index=True)
    D.to_csv(HERE / "results/snr_diagnostic.tsv", sep="\t", index=False, float_format="%.5g")
    show = ["R_quiet", "R_me3_only", "R_active", "R_bivalent", "R_ub_other", "R_ov_up", "R_ov_down",
            "adj_me3_only", "adj_active", "adj_bivalent", "adj_ub_other", "adj_ov_up", "adj_ov_down"]
    pd.set_option("display.width", 250)
    for (a, u), sub in D.groupby(["assay", "unit_type"]):
        print(f"\n=== {a} by {u}")
        print(sub[["unit"] + show].round(3).to_string(index=False))
        print("mean:", sub[show].mean().round(3).to_dict())


if __name__ == "__main__":
    main()
