# research/reviews/opus_audit/meth_result5/code/part1_selection.py
"""Part 1. Do the Result 5 direction, quadrant and effect-size panels
(sections 03b, 05, 07) depend on restricting to significant gene-body DMRs?

Inputs (read-only):
  * lab-convention deduplicated run-5 gene-body DMR tables written by
    classify_states.R (identical to _shared_config.R mc_dmr / hmc_dmr);
  * correct_gene_handoff.R coordinate-paired records (same interval for M and H);
  * Astra's adult count records and pool-level models
    (research/investigations/counts/results) for per-pair and edgeR checks.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import (AUTOSOMES, COUNTS, HANDOFF, PAIRS, STATES, chrom_bootstrap, write)

mc = pd.read_csv(STATES / "gene_mc_states_labconv.tsv", sep="\t")
hmc = pd.read_csv(STATES / "gene_hmc_states_labconv.tsv", sep="\t")
assert len(mc) == 20969 and len(hmc) == 20969

rows = []
# ---- 03b and 07 reproduction plus full distribution -----------------------
for mark, d in (("5mC", mc), ("5hmC", hmc)):
    x = d["mod_difference"] * 100
    sig = d["significant"].astype(bool)
    xs = x[sig]
    rec = {
        "mark": mark,
        "n_tested": len(x), "n_sig": int(sig.sum()),
        "sig_pct_increased (03b)": 100 * (xs > 0).mean(),
        "sig_n_increased": int((xs > 0).sum()), "sig_n_decreased": int((xs < 0).sum()),
        "sig_mean_pp (07 subtitle)": xs.mean(), "sig_median_pp": xs.median(),
        "all_pct_positive": 100 * (x > 0).mean(), "all_n_positive": int((x > 0).sum()),
        "all_n_negative": int((x < 0).sum()), "all_n_zero": int((x == 0).sum()),
        "all_mean_pp": x.mean(), "all_median_pp": x.median(),
        "all_q25_pp": x.quantile(.25), "all_q75_pp": x.quantile(.75),
        "nonsig_mean_pp": x[~sig].mean(), "nonsig_pct_positive": 100 * (x[~sig] > 0).mean(),
        "sig_min_abs_pp": xs.abs().min(),
        "sig_pct_abs_lt_1pp": 100 * (xs.abs() < 1).mean(),
        "all_pct_abs_lt_1pp": 100 * (x.abs() < 1).mean(),
        "all_n_ge_+2pp": int((x >= 2).sum()), "all_n_le_-2pp": int((x <= -2).sum()),
        "all_n_ge_+5pp": int((x >= 5).sum()), "all_n_le_-5pp": int((x <= -5).sum()),
    }
    if mark == "5mC":
        rec["sig_hyper_mean_pp (07 subtitle)"] = xs[xs > 0].mean()
    else:
        rec["sig_hypo_mean_pp (07 subtitle)"] = xs[xs < 0].mean()
    # chromosome bootstrap for the all-gene mean and percent positive (autosomes)
    a = d[d["chr"].isin(AUTOSOMES)].assign(x=lambda t: t["mod_difference"] * 100)
    rec["auto_mean_pp"] = a["x"].mean()
    rec["auto_mean_lo"], rec["auto_mean_hi"], _ = chrom_bootstrap(a, lambda t: t["x"].mean())
    rec["auto_pct_pos"] = 100 * (a["x"] > 0).mean()
    rec["auto_pct_pos_lo"], rec["auto_pct_pos_hi"], _ = chrom_bootstrap(
        a, lambda t: 100 * (t["x"] > 0).mean())
    rows.append(rec)
direction = pd.DataFrame(rows)
write(direction, "p1_direction_selected_vs_all.tsv")
print(direction.T.to_string())

# Effect size vs number of CpGs among significant genes: is the "gap" at zero
# a property of the data or of the q filter? Report significance rate by |d| bin.
bins = [0, 0.5, 1, 2, 3, 5, 10, 100]
eff = []
for mark, d in (("5mC", mc), ("5hmC", hmc)):
    ad = (d["mod_difference"].abs() * 100)
    cut = pd.cut(ad, bins, right=False)
    g = d.assign(bin=cut).groupby("bin", observed=False)
    for b, t in g:
        eff.append({"mark": mark, "abs_diff_bin_pp": str(b), "n_tested": len(t),
                    "n_sig": int(t["significant"].sum()),
                    "pct_sig": 100 * t["significant"].mean() if len(t) else np.nan,
                    "median_num_CpG": t["num_contexts"].median() if len(t) else np.nan})
write(pd.DataFrame(eff), "p1_significance_by_effect_bin.tsv")

# ---- 05 quadrant: co-significant versus all tested, same interval ---------
paired = pd.read_csv(HANDOFF / "cg_coordination_interval_calls.tsv", sep="\t")
assert len(paired) == 20991
paired["mcd"] = paired["mc_diff"] * 100
paired["hmcd"] = paired["hmc_diff"] * 100
paired["mc_s"] = paired["mc_q"] < .05
paired["hmc_s"] = paired["hmc_q"] < .05


def quadrants(t):
    q = pd.Series(np.select(
        [(t.mcd > 0) & (t.hmcd < 0), (t.mcd < 0) & (t.hmcd > 0),
         (t.mcd > 0) & (t.hmcd > 0), (t.mcd < 0) & (t.hmcd < 0)],
        ["Q4 mC up/hmC down", "Q2 mC down/hmC up", "Q1 both up", "Q3 both down"],
        default="on an axis"), index=t.index)
    return q


quad_rows = []
lab05 = None
for label, sub in (("co-significant (05, interval-paired)", paired[paired.mc_s & paired.hmc_s]),
                   ("all tested intervals", paired),
                   ("neither significant", paired[~paired.mc_s & ~paired.hmc_s]),
                   ("exactly one significant", paired[paired.mc_s ^ paired.hmc_s])):
    q = quadrants(sub).value_counts()
    n = len(sub)
    p_mc_up = (sub.mcd > 0).mean()
    p_hmc_dn = (sub.hmcd < 0).mean()
    rho = stats.spearmanr(sub.mcd, sub.hmcd).statistic if n > 2 else np.nan
    rec = {"population": label, "n": n, "rho_spearman": rho,
           "pct_mC_up": 100 * p_mc_up, "pct_hmC_down": 100 * p_hmc_dn,
           "pct_Q4_expected_if_signs_independent": 100 * p_mc_up * p_hmc_dn}
    for k in ["Q4 mC up/hmC down", "Q2 mC down/hmC up", "Q1 both up", "Q3 both down", "on an axis"]:
        rec[f"n_{k}"] = int(q.get(k, 0))
        rec[f"pct_{k}"] = 100 * q.get(k, 0) / n if n else np.nan
    quad_rows.append(rec)
# Lab reproduction with independent per-mark q dedup (section 05 exactly)
cs = mc[mc.significant][["gene", "mod_difference"]].merge(
    hmc[hmc.significant][["gene", "mod_difference"]], on="gene", suffixes=("_mc", "_hmc"))
lab_q4 = int(((cs.mod_difference_mc > 0) & (cs.mod_difference_hmc < 0)).sum())
quad_rows.append({"population": "co-significant (05 lab: symbol join, independent q dedup)",
                  "n": len(cs), "n_Q4 mC up/hmC down": lab_q4,
                  "pct_Q4 mC up/hmC down": 100 * lab_q4 / len(cs),
                  "pct_mC_up": 100 * (cs.mod_difference_mc > 0).mean(),
                  "pct_hmC_down": 100 * (cs.mod_difference_hmc < 0).mean(),
                  "pct_Q4_expected_if_signs_independent":
                      100 * (cs.mod_difference_mc > 0).mean() * (cs.mod_difference_hmc < 0).mean()})
quad = pd.DataFrame(quad_rows)
write(quad, "p1_quadrants_selected_vs_all.tsv")
print(quad.T.to_string())

# ---- Pool-level replication of the full-distribution shift ----------------
rec = pd.read_csv(COUNTS / "adult_genes_records.tsv.gz", sep="\t")
pair_rows = []
for mark in ("mc", "hmc", "modc"):
    for p in PAIRS:
        c = rec[f"evoC-Bap1-ctrl-{p}_{mark}"] / rec[f"evoC-Bap1-ctrl-{p}_total_c"]
        m = rec[f"evoC-Bap1-mut-{p}_{mark}"] / rec[f"evoC-Bap1-mut-{p}_total_c"]
        dd = 100 * (m - c)
        ok = np.isfinite(dd)
        pair_rows.append({"mark": mark, "pair": p, "n_genes": int(ok.sum()),
                          "mean_diff_pp": dd[ok].mean(), "median_diff_pp": dd[ok].median(),
                          "pct_positive": 100 * (dd[ok] > 0).mean()})
pairs = pd.DataFrame(pair_rows)
write(pairs, "p1_per_pair_distribution.tsv")
print(pairs.to_string())

# ---- edgeR (pool-level, sex + batch) call directions ----------------------
mod = pd.read_csv(COUNTS / "genes_sex_batch_models.tsv.gz", sep="\t")
er = mod[mod["method"] == "edgeR"]
ana = rec.loc[rec["analysis"].astype(str) == "True", "source_idx"]
er = er[er["source_idx"].isin(ana)]
er_rows = []
for mark in ("mc", "hmc", "modc"):
    t = er[er["mark"] == mark]
    s = t[t["q"] < .05]
    er_rows.append({"mark": mark, "n_tested_analysis_set": len(t), "n_q05": len(s),
                    "n_q05_up": int((s["beta"] > 0).sum()), "n_q05_down": int((s["beta"] < 0).sum()),
                    "pct_up_of_calls": 100 * (s["beta"] > 0).mean(),
                    "all_pct_delta_positive": 100 * (t["delta"] > 0).mean(),
                    "all_mean_delta_pp": t["delta"].mean()})
write(pd.DataFrame(er_rows), "p1_edger_directions.tsv")
print(pd.DataFrame(er_rows).to_string())
