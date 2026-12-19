# research/reviews/opus_audit/meth_result5/code/part2_states.py
"""Part 2. "Active promoters are increasingly methylated while repressed
promoters are losing methylation" (Methylation Result 5; sections 10, 22, 30).

Rebuilds the chromatin-state tables with denominators from ALL tested units,
using (a) the lab's gene-body unit and lab state labels (exact reproduction of
section 10), and (b) the actual run-5 promoter (1 kb upstream) and TSS-region
DMR records, classified on the promoter interval itself.
"""
import numpy as np
import pandas as pd

from common import (AUTOSOMES, COUNTS, PAIRS, STATE_ORDER, STATES, chrom_bootstrap, write)


def state_table(d, unit, mark):
    rows = []
    x = d["mod_difference"] * 100
    for s in STATE_ORDER + ["ALL"]:
        m = np.ones(len(d), bool) if s == "ALL" else (d["chromatin_state"] == s).to_numpy()
        t, xs = d[m], x[m]
        sig = t["significant"].astype(bool)
        n = len(t)
        rows.append({
            "unit": unit, "mark": mark, "chromatin_state": s, "n_tested": n,
            "n_sig_up": int((sig & (xs > 0)).sum()), "n_sig_down": int((sig & (xs < 0)).sum()),
            "n_not_sig": int((~sig).sum()),
            "pct_sig_up_of_tested": 100 * (sig & (xs > 0)).sum() / n if n else np.nan,
            "pct_sig_down_of_tested": 100 * (sig & (xs < 0)).sum() / n if n else np.nan,
            "pct_up_among_sig (lab metric)": 100 * (sig & (xs > 0)).sum() / sig.sum() if sig.sum() else np.nan,
            "mean_diff_pp_all": xs.mean(), "median_diff_pp_all": xs.median(),
            "pct_positive_all": 100 * (xs > 0).mean() if n else np.nan,
            "median_ctrl_level_pct": 100 * t["mean_mod_group1"].median(),
            "median_num_CpG": t["num_contexts"].median(), "median_width_bp": t["width_bp"].median(),
        })
    return pd.DataFrame(rows)


tables = []
# ---- (a) gene bodies, lab unit and labels ----------------------------------
gm = pd.read_csv(STATES / "gene_mc_states_labconv.tsv", sep="\t")
gh = pd.read_csv(STATES / "gene_hmc_states_labconv.tsv", sep="\t")
tables += [state_table(gm, "gene body (lab sections 10/22/30)", "5mC"),
           state_table(gh, "gene body (lab sections 10/22/30)", "5hmC")]

# ---- (b) actual promoter and TSS-region records -----------------------------
prom = {}
for unit, label in (("prom", "promoter, 1 kb upstream (state of promoter interval)"),
                    ("tss", "TSS region (state of TSS interval)")):
    for mark, mlabel in (("mc", "5mC"), ("hmc", "5hmC")):
        d = pd.read_csv(STATES / f"{unit}_{mark}_states.tsv", sep="\t")
        n0 = len(d)
        d = d.drop_duplicates(["chr", "start", "end"]).reset_index(drop=True)
        print(f"{unit} {mark}: {n0} records, {len(d)} unique intervals")
        prom[(unit, mark)] = d
        tables.append(state_table(d, label, mlabel))
st = pd.concat(tables, ignore_index=True)
write(st, "p2_state_tables_all_tested.tsv")
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(st[["unit", "mark", "chromatin_state", "n_tested", "n_sig_up", "n_sig_down",
              "pct_sig_up_of_tested", "pct_sig_down_of_tested", "pct_up_among_sig (lab metric)",
              "mean_diff_pp_all", "pct_positive_all", "median_ctrl_level_pct",
              "median_num_CpG"]].to_string())

# ---- gene-body state versus own-promoter state ------------------------------
pm = prom[("prom", "mc")][["gene", "chromatin_state", "mod_difference", "significant"]].rename(
    columns={"chromatin_state": "promoter_state", "mod_difference": "prom_mc_diff",
             "significant": "prom_mc_sig"})
pm = pm.drop_duplicates("gene")
x = gm[["gene", "chromatin_state", "mod_difference", "significant"]].merge(pm, on="gene", how="left")
ct = pd.crosstab(x["chromatin_state"], x["promoter_state"].fillna("no promoter record"))
ct = ct.reindex(index=STATE_ORDER)
ct.insert(0, "gene_body_state", ct.index)
write(ct.reset_index(drop=True), "p2_genebody_vs_promoter_state.tsv")
print(ct.to_string())

# ---- Chromosome-bootstrap contrasts: Active vs Repressed -------------------
boot_rows = []
for unit, d_mc, d_hmc in (("gene body", gm, gh),
                          ("promoter 1kb", prom[("prom", "mc")], prom[("prom", "hmc")])):
    for mark, d in (("5mC", d_mc), ("5hmC", d_hmc)):
        a = d[d["chr"].isin(AUTOSOMES) & d["chromatin_state"].isin(
            ["Active_Promoter", "Repressed_Promoter"])].copy()
        a["x"] = a["mod_difference"] * 100
        a["act"] = a["chromatin_state"] == "Active_Promoter"

        def mean_gap(t):
            return t.loc[t.act, "x"].mean() - t.loc[~t.act, "x"].mean()

        def up_gap(t):
            s = t["significant"].astype(bool)
            return 100 * ((s & (t.x > 0))[t.act].mean() - (s & (t.x > 0))[~t.act].mean())

        def down_gap(t):
            s = t["significant"].astype(bool)
            return 100 * ((s & (t.x < 0))[t.act].mean() - (s & (t.x < 0))[~t.act].mean())

        for name, f in (("mean diff Active - Repressed (pp)", mean_gap),
                        ("sig-up rate Active - Repressed (pct points of tested)", up_gap),
                        ("sig-down rate Active - Repressed (pct points of tested)", down_gap)):
            lo, hi, nb = chrom_bootstrap(a, f)
            boot_rows.append({"unit": unit, "mark": mark, "contrast": name,
                              "n_active": int(a.act.sum()), "n_repressed": int((~a.act).sum()),
                              "estimate": f(a), "chrom_boot_lo": lo, "chrom_boot_hi": hi,
                              "n_boot": nb})
boots = pd.DataFrame(boot_rows)
write(boots, "p2_active_vs_repressed_bootstrap.tsv")
print(boots.to_string())

# ---- Power: stratify gene bodies by number of CpGs --------------------------
gm2 = gm.copy()
gm2["cpg_quintile"] = pd.qcut(gm2["num_contexts"], 5, labels=[f"Q{i}" for i in range(1, 6)])
gm2["x"] = gm2["mod_difference"] * 100
strat = []
for (q, s), t in gm2[gm2.chromatin_state.isin(["Active_Promoter", "Repressed_Promoter", "Unmarked"])]\
        .groupby(["cpg_quintile", "chromatin_state"], observed=True):
    sig = t["significant"].astype(bool)
    strat.append({"cpg_quintile": q, "cpg_range": f"{int(t.num_contexts.min())}-{int(t.num_contexts.max())}",
                  "chromatin_state": s, "n": len(t),
                  "pct_sig_up": 100 * (sig & (t.x > 0)).mean(), "pct_sig_down": 100 * (sig & (t.x < 0)).mean(),
                  "mean_diff_pp": t.x.mean(), "pct_positive": 100 * (t.x > 0).mean(),
                  "median_ctrl_mC_pct": 100 * t.mean_mod_group1.median()})
write(pd.DataFrame(strat), "p2_genebody_states_by_cpg_quintile.tsv")
print(pd.DataFrame(strat).to_string())

# ---- Pool-level checks: per-pair means and edgeR calls by state ------------
rec = pd.read_csv(COUNTS / "adult_genes_records.tsv.gz", sep="\t")
mod = pd.read_csv(COUNTS / "genes_sex_batch_models.tsv.gz", sep="\t")
er = mod[mod["method"] == "edgeR"].pivot(index="source_idx", columns="mark", values=["q", "beta"])
er.columns = [f"{a}_{b}" for a, b in er.columns]
key = gm[["chr", "start", "end", "gene", "chromatin_state"]].rename(
    columns={"chr": "chrom", "gene": "name"})
j = key.merge(rec, on=["chrom", "start", "end", "name"], how="inner")
print(f"gene-body states joined to count records: {len(j)} of {len(gm)}")
j = j.merge(er, left_on="source_idx", right_index=True, how="left")
pool_rows = []
for s in STATE_ORDER + ["ALL"]:
    t = j if s == "ALL" else j[j.chromatin_state == s]
    ta = t[t["analysis"].astype(str) == "True"]
    r = {"chromatin_state": s, "n_joined": len(t), "n_edgeR_analysis_set": len(ta)}
    for mark in ("mc", "hmc"):
        q, b = ta[f"q_{mark}"], ta[f"beta_{mark}"]
        r[f"{mark}_edgeR_pct_up_of_tested"] = 100 * ((q < .05) & (b > 0)).mean() if len(ta) else np.nan
        r[f"{mark}_edgeR_pct_down_of_tested"] = 100 * ((q < .05) & (b < 0)).mean() if len(ta) else np.nan
        for p in PAIRS:
            c = t[f"evoC-Bap1-ctrl-{p}_{mark}"] / t[f"evoC-Bap1-ctrl-{p}_total_c"]
            m = t[f"evoC-Bap1-mut-{p}_{mark}"] / t[f"evoC-Bap1-mut-{p}_total_c"]
            r[f"{mark}_mean_diff_pp_pair_{p}"] = 100 * (m - c).mean()
    pool_rows.append(r)
pool = pd.DataFrame(pool_rows)
write(pool, "p2_genebody_states_pool_level.tsv")
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(pool.to_string())
