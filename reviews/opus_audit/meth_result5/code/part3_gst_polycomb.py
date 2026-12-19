# research/reviews/opus_audit/meth_result5/code/part3_gst_polycomb.py
"""Part 3. "Heatmap shows that MeCP2 down sites are specific to polycomb
targets" (Methylation Result 5; section 63 heatmap, section 30 Fisher logic).

Section 63 clustered only significant MeCP2-GST peaks (random 5,000 of 8,886)
and never compared them with peaks below the DiffBind threshold. Here:
  * Peak level (section 63 classification): all 202,650 tested GST peaks,
    Down / Up versus below-threshold ("invariant") peaks, by chromatin state,
    with Conc-stratified Mantel-Haenszel odds ratios and chromosome bootstrap.
  * Gene level (section 30 Fisher logic): Polycomb gene definitions from
    section 30 crossed with GST direction from the corrected all-assigned
    handoff (research/reviews/audit_methylation/correct_gene_handoff.R),
    comparing loss genes with below-threshold genes.
"""
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable

from common import (AUTOSOMES, HANDOFF, POLYCOMB_BROAD, STATE_ORDER, STATES, SEED, write)

g = pd.read_csv(STATES / "gst_peaks_states.tsv.gz", sep="\t")
assert len(g) == 202650, len(g)
g["pc_broad"] = g["chromatin_state"].isin(POLYCOMB_BROAD)
g["pc_strict"] = g["chromatin_state"].isin({"Repressed_Promoter", "Polycomb"})
g["k27me3_any"] = g["H3K27me3"].astype(bool)
g["conc_decile"] = pd.qcut(g["Conc"], 10, labels=False, duplicates="drop")
print(g["mecp2_class"].value_counts())

# ---- per-state rates with all tested peaks as denominator -----------------
rows = []
for s in STATE_ORDER + ["ALL"]:
    t = g if s == "ALL" else g[g.chromatin_state == s]
    n = len(t)
    nd = int((t.mecp2_class == "MeCP2 Down").sum()); nu = int((t.mecp2_class == "MeCP2 Up").sum())
    rows.append({"chromatin_state": s, "n_tested_peaks": n, "n_down": nd, "n_up": nu,
                 "n_below_threshold": n - nd - nu,
                 "pct_down_of_tested": 100 * nd / n, "pct_up_of_tested": 100 * nu / n,
                 "share_of_all_down_peaks_pct": 100 * nd / (g.mecp2_class == "MeCP2 Down").sum(),
                 "share_of_all_up_peaks_pct": 100 * nu / (g.mecp2_class == "MeCP2 Up").sum(),
                 "share_of_below_threshold_pct": 100 * (n - nd - nu) / (g.mecp2_class == "Not Significant").sum(),
                 "mean_log2_fold_all": t.Fold.mean(), "pct_fold_negative_all": 100 * (t.Fold < 0).mean(),
                 "median_Conc": t.Conc.median()})
per_state = pd.DataFrame(rows)
write(per_state, "p3_gst_peaks_per_state.tsv")
print(per_state.to_string())


def boot_or(t, flag, case, ctrl, n=2000, seed=SEED):
    """Chromosome-bootstrap 95% interval of the case-vs-control log odds ratio.

    Aggregates the 2x2 cells per chromosome once, then resamples chromosomes.
    """
    rng = np.random.default_rng(seed)
    t = t[t.mecp2_class.isin([case, ctrl])]
    cells = pd.DataFrame({
        "a": (t.mecp2_class == case) & t[flag], "b": (t.mecp2_class == case) & ~t[flag],
        "c": (t.mecp2_class == ctrl) & t[flag], "d": (t.mecp2_class == ctrl) & ~t[flag],
        "chr": t["chr"]}).groupby("chr").sum().to_numpy(float)
    idx = rng.integers(0, len(cells), size=(n, len(cells)))
    s = cells[idx].sum(axis=1)
    ok = (s > 0).all(axis=1)
    lor = np.log(s[ok, 0] * s[ok, 3] / (s[ok, 1] * s[ok, 2]))
    return np.exp(np.quantile(lor, [.025, .975]))


or_rows = []
comparators = {"below threshold (FDR>=0.05)": g.mecp2_class == "Not Significant",
               "strict invariant (FDR>=0.5)": (g.mecp2_class == "Not Significant") & (g.FDR >= 0.5)}
for flag, flag_label in (("pc_broad", "Repressed_Promoter+Polycomb+Bivalent (section 30 broad)"),
                         ("pc_strict", "Repressed_Promoter+Polycomb (section 30 strict)"),
                         ("k27me3_any", "any H3K27me3 peak overlap")):
    for case in ("MeCP2 Down", "MeCP2 Up"):
        for comp_label, comp_mask in comparators.items():
            t = g[(g.mecp2_class == case) | comp_mask].copy()
            t["mecp2_class"] = np.where(t.mecp2_class == case, case, "comparator")
            a = int(((t.mecp2_class == case) & t[flag]).sum()); b = int(((t.mecp2_class == case) & ~t[flag]).sum())
            c = int(((t.mecp2_class == "comparator") & t[flag]).sum()); d = int(((t.mecp2_class == "comparator") & ~t[flag]).sum())
            orr, p = fisher_exact([[a, b], [c, d]])
            # Mantel-Haenszel across Conc deciles (power / signal strength)
            tabs = []
            for _, s in t.groupby("conc_decile"):
                tab = np.array([[((s.mecp2_class == case) & s[flag]).sum(), ((s.mecp2_class == case) & ~s[flag]).sum()],
                                [((s.mecp2_class == "comparator") & s[flag]).sum(), ((s.mecp2_class == "comparator") & ~s[flag]).sum()]], float)
                if tab[0].sum() > 0 and tab[1].sum() > 0:
                    tabs.append(tab + 0.5 * (tab.min() == 0))
            st = StratifiedTable(tabs)
            lo, hi = boot_or(t[t.chr.isin(AUTOSOMES)], flag, case, "comparator")
            or_rows.append({"polycomb_definition": flag_label, "case": case, "comparator": comp_label,
                            "case_polycomb": a, "case_other": b, "comp_polycomb": c, "comp_other": d,
                            "pct_case_in_polycomb": 100 * a / (a + b),
                            "pct_comp_in_polycomb": 100 * c / (c + d),
                            "pct_polycomb_peaks_that_are_case": 100 * a / (a + c),
                            "OR_fisher": orr, "p_fisher": p,
                            "OR_MH_conc_deciles": st.oddsratio_pooled,
                            "OR_autosome_chrom_boot_lo": lo, "OR_autosome_chrom_boot_hi": hi})
ors = pd.DataFrame(or_rows)
write(ors, "p3_gst_peaks_polycomb_odds.tsv")
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(ors.to_string())

# ---- Gene level, section 30 Fisher logic with the corrected handoff --------
gm = pd.read_csv(STATES / "gene_mc_states_labconv.tsv", sep="\t")
gm = gm.drop_duplicates("gene")
gst = pd.read_csv(HANDOFF / "mecp2_gene_level_all_assigned.tsv", sep="\t")
u = gm[["gene", "chr", "chromatin_state", "H3K27me3"]].merge(gst, on="gene", how="inner")
print(f"Gene universe: {len(gm)} gene-body symbols, {len(gst)} GST-assigned symbols, {len(u)} both")
u["pc_broad"] = u.chromatin_state.isin(POLYCOMB_BROAD)
u["pc_strict"] = u.chromatin_state.isin({"Repressed_Promoter", "Polycomb"})
u["k27me3_body"] = u["H3K27me3"].astype(bool)
u["npk_q"] = pd.qcut(u.mecp2_n_peaks, 5, labels=False, duplicates="drop")
gene_rows = []
outcomes = {
    "nearest peak loss vs nearest below threshold": (u.GST_nearest_direction == "loss", u.GST_nearest_direction == "below_threshold"),
    "nearest peak gain vs nearest below threshold": (u.GST_nearest_direction == "gain", u.GST_nearest_direction == "below_threshold"),
    "any loss only vs no significant peak": (u.GST_any_direction == "loss_only", u.GST_any_direction == "below_threshold"),
    "any loss (loss_only or both) vs no significant peak": (u.GST_any_direction.isin(["loss_only", "both"]), u.GST_any_direction == "below_threshold"),
    "any gain (gain_only or both) vs no significant peak": (u.GST_any_direction.isin(["gain_only", "both"]), u.GST_any_direction == "below_threshold"),
}
for flag, flab in (("pc_broad", "section 30 broad (Rep+Pol+Biv)"), ("pc_strict", "section 30 strict (Rep+Pol)"),
                   ("k27me3_body", "section 30 H3K27me3 gene-body overlap")):
    for olab, (case, ctrl) in outcomes.items():
        t = u[case | ctrl]
        cs = case[case | ctrl]
        a = int((cs & t[flag]).sum()); b = int((cs & ~t[flag]).sum())
        c = int((~cs & t[flag]).sum()); d = int((~cs & ~t[flag]).sum())
        orr, p = fisher_exact([[a, b], [c, d]])
        tabs = []
        for _, s in t.assign(cs=cs).groupby("npk_q"):
            tab = np.array([[(s.cs & s[flag]).sum(), (s.cs & ~s[flag]).sum()],
                            [(~s.cs & s[flag]).sum(), (~s.cs & ~s[flag]).sum()]], float)
            if tab[0].sum() > 0 and tab[1].sum() > 0:
                tabs.append(tab + 0.5 * (tab.min() == 0))
        mh = StratifiedTable(tabs).oddsratio_pooled if tabs else np.nan
        gene_rows.append({"polycomb_definition": flab, "outcome": olab,
                          "case_polycomb": a, "case_other": b, "comp_polycomb": c, "comp_other": d,
                          "pct_case_polycomb": 100 * a / (a + b) if a + b else np.nan,
                          "pct_comp_polycomb": 100 * c / (c + d) if c + d else np.nan,
                          "OR_fisher": orr, "p_fisher": p, "OR_MH_by_n_assigned_peaks": mh})
genes = pd.DataFrame(gene_rows)
write(genes, "p3_gst_genes_polycomb_section30_logic.tsv")
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(genes.to_string())
