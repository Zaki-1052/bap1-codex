# research/investigations/ub_composition/sensitivity/code/matched.py
"""Distance-matched comparisons for the H2AK119ub composition study (primary read filter q30_dedup).

Motivation: the loss in quiet chromatin deepens with distance from control H3K27ac peaks (results/
distance_summary.tsv), so comparisons between classes with different distance distributions are
confounded. Two direct standardisations, computed per library and then date-paired:

1. me3_only versus quiet at matched distance. For each stratum d (distance class, or distance class x
   genic/intergenic), the quiet count c_q,d is rescaled to H3K27me3-only territory: expected_me3 =
   sum_d c_q,d * T_me3,d / T_q,d. log2 mut/ctrl of observed me3_only minus log2 mut/ctrl of this
   expected count is the me3-specific effect beyond quiet chromatin at the same distance.
2. Expression tiers within quiet gene bodies, each standardised to the distance distribution of all
   quiet genic territory (sum_d c_t,d * T_all,d / T_t,d).
Also writes per-stratum date effects so every standardised value can be traced.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from summarize_variants import load, decode_main, effects, long_effects, summarise, DIST_NAMES, NDIST


def strata_counts(m, sel, key):
    return m[sel].groupby(["srr"] + key)["count"].sum().unstack(key, fill_value=0)


def standardised(m, tm, sel_src, sel_ref, key):
    """Per-library count of the source selection reweighted to the reference territory distribution over key."""
    c = strata_counts(m, sel_src(m), key)
    ts = tm[sel_src(tm)].groupby(key)["count"].sum()
    tr = tm[sel_ref(tm)].groupby(key)["count"].sum()
    common = ts.index.intersection(tr.index)
    common = [k for k in common if ts[k] > 0 and tr[k] > 0]
    missing_ref = tr.drop(common, errors="ignore").sum() / tr.sum()
    w = (tr[common] / ts[common])
    c = c.reindex(columns=common, fill_value=0)
    # observed reference-selection counts restricted to the same common strata (like-for-like comparison)
    obs = strata_counts(m, sel_ref(m), key).reindex(columns=common, fill_value=0).sum(axis=1)
    return (c * w).sum(axis=1), float(missing_ref), obs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    cnt, rec, terr, meta = load(a.counts)
    m = decode_main(cnt[(cnt.mapping == "lab") & (cnt.variant == "q30_dedup") & (cnt.scheme == "main")])
    tm = decode_main(terr[terr.scheme == "main"].rename(columns={"bins": "count"}).assign(srr="T"))
    m["genic"] = (m.tierN > 0).astype(int)
    tm["genic"] = (tm.tierN > 0).astype(int)
    tot = m[m.lab != 7].groupby("srr")["count"].sum()

    is_me3 = lambda d: d.lab == 6
    is_quiet = lambda d: d.lab.isin([0, 1])
    is_qg = lambda d: d.lab == 1
    rows, notes = [], []
    # ---- 1. me3_only vs quiet, matched on distance (and distance x genic) ----
    for key in (["dac"], ["dac", "genic"]):
        tag = "x".join(key)
        exp_me3, miss, obs_common = standardised(m, tm, is_quiet, is_me3, key)
        obs = m[is_me3(m)].groupby("srr")["count"].sum()
        sh = pd.DataFrame({"me3_only": obs / tot, "me3_only_common_strata": obs_common / tot,
                           f"quiet_std_to_me3_{tag}": exp_me3 / tot,
                           "quiet_unmatched": m[is_quiet(m)].groupby("srr")["count"].sum() / tot})
        e = effects(sh, meta)
        e[f"me3_only_minus_quiet_std_{tag}"] = e["me3_only_common_strata"] - e[f"quiet_std_to_me3_{tag}"]
        e["me3_only_minus_quiet_unmatched"] = e["me3_only"] - e["quiet_unmatched"]
        rows.append(long_effects(e, f"me3_vs_quiet_matched_{tag}"))
        notes.append({"comparison": f"me3_vs_quiet_matched_{tag}", "me3_territory_without_quiet_stratum": miss})
    # per-stratum me3 and quiet effects (distance only), for traceability
    for name, sel in [("me3_only", is_me3), ("quiet", is_quiet), ("quiet_inter", lambda d: d.lab == 0),
                      ("quiet_genic", is_qg), ("bivalent", lambda d: d.lab == 5), ("ub_other", lambda d: d.lab == 3),
                      ("flank", lambda d: d.lab == 2)]:
        c = strata_counts(m, sel(m), ["dac"]).reindex(columns=range(NDIST), fill_value=0)
        c.columns = DIST_NAMES
        sh = c.div(tot, axis=0).replace(0, np.nan)
        e = effects(sh, meta)
        lf = long_effects(e, f"by_distance_{name}")
        rows.append(lf)
        if name == "me3_only":
            e_me3 = e.set_index("date")[DIST_NAMES]
        if name == "quiet":
            e_q = e.set_index("date")[DIST_NAMES]
    # per-stratum me3_only minus quiet at the same distance class, per date (no reweighting)
    dd = (e_me3 - e_q).reset_index()
    dd.insert(1, "n_ctrl", np.nan)
    dd.insert(2, "n_mut", np.nan)
    rows.append(long_effects(dd, "by_distance_me3_only_minus_quiet"))
    # ---- 2. expression tiers inside quiet gene bodies, standardised to all quiet genic territory ----
    for tcol in ["tierN", "tierT"]:
        sh = {}
        for t, name in [(1, "unmatched"), (2, "filtered"), (3, "T1_low"), (4, "T2_mid"), (5, "T3_top")]:
            src = lambda d, t=t: (d.lab == 1) & (d[tcol] == t)
            s, miss, _ = standardised(m, tm, src, is_qg, ["dac"])
            sh[f"quiet_genic_{name}_std"] = s / tot
            notes.append({"comparison": f"{tcol}_{name}_std_to_quiet_genic_dac", "me3_territory_without_quiet_stratum": np.nan,
                          "reference_territory_without_source_stratum": miss})
        sh = pd.DataFrame(sh)
        e = effects(sh, meta)
        e["T3_minus_T1_std"] = e["quiet_genic_T3_top_std"] - e["quiet_genic_T1_low_std"]
        e["filtered_minus_T3_std"] = e["quiet_genic_filtered_std"] - e["quiet_genic_T3_top_std"]
        rows.append(long_effects(e, f"expression_std_dac_{tcol}"))
        # per tier x distance (unstandardised), for traceability
        for t, name in [(2, "filtered"), (3, "T1_low"), (4, "T2_mid"), (5, "T3_top")]:
            c = strata_counts(m, (m.lab == 1) & (m[tcol] == t), ["dac"]).reindex(columns=range(NDIST), fill_value=0)
            c.columns = DIST_NAMES
            e = effects(c.div(tot, axis=0).replace(0, np.nan), meta)
            rows.append(long_effects(e, f"by_distance_quiet_genic_{tcol}_{name}"))
    lf = pd.concat(rows, ignore_index=True)
    lf.to_csv(out / "matched_date_effects.tsv", sep="\t", index=False)
    summarise(lf, ["setting"]).to_csv(out / "matched_summary.tsv", sep="\t", index=False)
    pd.DataFrame(notes).to_csv(out / "matched_notes.tsv", sep="\t", index=False)
    # territory of me3_only / quiet / quiet genic tiers by distance class
    tt = []
    for name, sel in [("me3_only", is_me3), ("quiet", is_quiet), ("quiet_genic", is_qg),
                      ("quiet_genic_T3_top", lambda d: (d.lab == 1) & (d.tierN == 5)),
                      ("quiet_genic_T1_low", lambda d: (d.lab == 1) & (d.tierN == 3)),
                      ("quiet_genic_filtered", lambda d: (d.lab == 1) & (d.tierN == 2))]:
        b = tm[sel(tm)].groupby("dac")["count"].sum().reindex(range(NDIST), fill_value=0)
        tt.append(pd.DataFrame({"class": name, "distance": DIST_NAMES, "bp": b.to_numpy() * 50,
                                "fraction_of_class": b.to_numpy() / b.sum()}))
    pd.concat(tt).to_csv(out / "matched_territory_by_distance.tsv", sep="\t", index=False)
    print("done")


if __name__ == "__main__":
    main()
