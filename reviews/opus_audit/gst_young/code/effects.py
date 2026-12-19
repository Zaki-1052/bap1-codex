# research/reviews/opus_audit/gst_young/code/effects.py
"""Young versus adult GST genotype effects at sites selected in adults.

Region set: the lab's adult 7 v 7 regions (autosomal, 36,413), q15 fragment counts from count.py.
Site sets
  lab_up / lab_down : lab 7 v 7 FDR < 0.05, Fold > 0 / < 0 (selected using 250724 + 250917 libraries)
  lab_ns            : lab FDR > 0.5 (comparator; "unchanged adult peaks")
  ho_up / ho_down   : DiffBind-equivalent DESeq2 on run 250917 only (5 v 5), padj < 0.05
                      (scratch deseq_adult_a250917_5v5.tsv.gz from de_runs.R); 250724 and 260404 are held out.
Library measures (log2)
  lib  : log2(fragments in set / autosomal q15 fragments)          (DiffBind library-size scale)
  rel  : log2(fragments in set / fragments in lab_ns regions)      (relative to unchanged adult peaks)
Group effect per run = mean log2 measure in mutants - mean in controls (mutant minus control).
Runs: a250917 (5 v 5), a250724 (2 v 2), a260404 (1 v 1, not in the lab 7 v 7), P13 260226 (5 v 5), P12 260404 (2 v 2).
Uncertainty
  chromosome jackknife over 19 autosomes (genomic sampling, libraries fixed), t(18) intervals;
  replicate level for the 5 v 5 runs: Welch interval and exact relabelling p (252 splits);
  ratio young/adult: jackknife of the ratio.
Per-site
  x = lab-scale per-site log2 ratio in the selecting libraries (7 v 7), y = per-site log2 ratio in a measuring run.
  slope(y ~ x) over lab-significant sites; young/held-out-adult slope ratio (regression dilution in x is shared).
  Sign agreement at lab_up/lab_down sites against lab_ns sites matched on adult control abundance decile.
Outputs: results/effects_aggregate.tsv, results/effects_slopes.tsv, results/effects_signs.tsv, results/effects_relabel.tsv
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")
AUT = [f"chr{i}" for i in range(1, 20)]

lib = pd.read_csv(RES / "library_table.tsv", sep="\t", dtype={"batch": str})
reg = pd.read_csv(RES / "regions_adult.tsv.gz", sep="\t")
C = pd.read_parquet(SCR / "counts_adult_q15.parquet")
assert (C.rid.values == reg.rid.values).all()
ho = pd.read_csv(SCR / "deseq_adult_a250917_5v5.tsv.gz", sep="\t")
reg = reg.merge(ho[["rid", "padj", "lfc"]].rename(columns={"padj": "ho_padj", "lfc": "ho_lfc"}), on="rid", how="left")
reg["ho_padj"] = reg.ho_padj.fillna(1.0)
assert (C.rid.values == reg.rid.values).all()

SETS = {
    "lab_up": (reg.FDR < 0.05) & (reg.Fold > 0),
    "lab_down": (reg.FDR < 0.05) & (reg.Fold < 0),
    "lab_ns": reg.FDR > 0.5,
    "ho_up": (reg.ho_padj < 0.05) & (reg.ho_lfc > 0),
    "ho_down": (reg.ho_padj < 0.05) & (reg.ho_lfc < 0),
}
RUNS = {
    "a250917": ("adult", "250917"), "a250724": ("adult", "250724"), "a260404": ("adult", "260404"),
    "P13": ("P13", "260226"), "P12": ("P12", "260404"),
}


def run_libs(run):
    st, b = RUNS[run]
    L = lib[(lib.stage == st) & (lib.batch == b)]
    return L[L.genotype == "ctrl"].track.tolist(), L[L.genotype == "mut"].track.tolist()


def set_sums(mask, chrom_keep=None):
    m = mask.values.copy()
    if chrom_keep is not None:
        m &= reg.chrom.isin(chrom_keep).values
    return C.loc[m, lib.track].sum(axis=0)


def lib_measures(setname, chrom_keep=None):
    s = set_sums(SETS[setname], chrom_keep)
    ns = set_sums(SETS["lab_ns"], chrom_keep)
    # library size kept at the full autosomal q15 total in jackknife replicates: dropping one chromosome
    # changes every library's denominator by a similar fraction, which cancels in genotype differences.
    tot = lib.set_index("track").aut_frag_q15
    return {"lib": np.log2(s / tot.loc[s.index]), "rel": np.log2(s / ns)}


def effect(meas, run):
    c, m = run_libs(run)
    return float(meas[m].mean() - meas[c].mean())


def aggregate():
    rows, relab = [], []
    for setname in ("lab_up", "lab_down", "ho_up", "ho_down"):
        full = lib_measures(setname)
        jk = {ch: lib_measures(setname, [x for x in AUT if x != ch]) for ch in AUT}
        for scale in ("lib", "rel"):
            eff = {r: effect(full[scale], r) for r in RUNS}
            jke = {r: np.array([effect(jk[ch][scale], r) for ch in AUT]) for r in RUNS}
            n = len(AUT)
            tq = stats.t.ppf(0.975, n - 1)
            for r in RUNS:
                se = np.sqrt((n - 1) / n * ((jke[r] - jke[r].mean()) ** 2).sum())
                c, m = run_libs(r)
                row = dict(site_set=setname, n_sites=int(SETS[setname].sum()), scale=scale, run=r,
                           n_ctrl=len(c), n_mut=len(m), effect=eff[r], jk_lo=eff[r] - tq * se, jk_hi=eff[r] + tq * se)
                if len(c) >= 2 and len(m) >= 2:
                    a, b = full[scale][m].values, full[scale][c].values
                    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
                    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
                    w = stats.t.ppf(0.975, df) * np.sqrt(va + vb)
                    row.update(rep_lo=eff[r] - w, rep_hi=eff[r] + w, welch_df=df)
                    # exact relabelling within run
                    libs = c + m
                    vals = full[scale][libs].values
                    obs = eff[r]
                    null = []
                    for idx in itertools.combinations(range(len(libs)), len(m)):
                        mm = np.zeros(len(libs), bool); mm[list(idx)] = True
                        null.append(vals[mm].mean() - vals[~mm].mean())
                    null = np.array(null)
                    row.update(relabel_n=len(null), relabel_p_two=float((np.abs(null) >= abs(obs) - 1e-12).mean()))
                rows.append(row)
            # ratios young / adult held-out
            for yr in ("P13", "P12"):
                for ar in ("a260404", "a250724", "a250917"):
                    rat = eff[yr] / eff[ar]
                    jr = jke[yr] / jke[ar]
                    se = np.sqrt((n - 1) / n * ((jr - jr.mean()) ** 2).sum())
                    rows.append(dict(site_set=setname, n_sites=int(SETS[setname].sum()), scale=scale,
                                     run=f"ratio_{yr}/{ar}", effect=rat, jk_lo=rat - tq * se, jk_hi=rat + tq * se))
    A = pd.DataFrame(rows)
    A.to_csv(RES / "effects_aggregate.tsv", sep="\t", index=False)
    return A


def per_site():
    tot = lib.set_index("track").aut_frag_q15
    N = C[lib.track] / (tot / tot.mean())  # library-size normalized counts
    sel_c = lib[(lib.stage == "adult") & lib.batch.isin(["250724", "250917"]) & (lib.genotype == "ctrl")].track
    sel_m = lib[(lib.stage == "adult") & lib.batch.isin(["250724", "250917"]) & (lib.genotype == "mut")].track
    pc = 1.0
    x = np.log2(N[sel_m].mean(axis=1) + pc) - np.log2(N[sel_c].mean(axis=1) + pc)
    ys = {}
    for r in RUNS:
        c, m = run_libs(r)
        ys[r] = np.log2(N[m].mean(axis=1) + pc) - np.log2(N[c].mean(axis=1) + pc)
    sig = (reg.FDR < 0.05).values
    rows = []
    for scope, msk in (("lab_sig", sig), ("all_regions", np.ones(len(reg), bool))):
        for r in RUNS:
            def slope(mk):
                xx, yy = x[mk].values, ys[r][mk].values
                return np.polyfit(xx, yy, 1)[0]
            b = slope(msk)
            jk = np.array([slope(msk & (reg.chrom != ch).values) for ch in AUT])
            n = len(AUT); se = np.sqrt((n - 1) / n * ((jk - jk.mean()) ** 2).sum()); tq = stats.t.ppf(0.975, n - 1)
            rows.append(dict(scope=scope, n_sites=int(msk.sum()), run=r, slope=b, jk_lo=b - tq * se, jk_hi=b + tq * se,
                             pearson=float(np.corrcoef(x[msk], ys[r][msk])[0, 1]), _jk=jk))
    S = pd.DataFrame(rows)
    extra = []
    for scope in ("lab_sig", "all_regions"):
        s = S[S.scope == scope].set_index("run")
        for yr in ("P13", "P12"):
            for ar in ("a260404", "a250724"):
                rat = s.loc[yr, "slope"] / s.loc[ar, "slope"]
                jr = s.loc[yr, "_jk"] / s.loc[ar, "_jk"]
                n = len(AUT); se = np.sqrt((n - 1) / n * ((jr - jr.mean()) ** 2).sum()); tq = stats.t.ppf(0.975, n - 1)
                extra.append(dict(scope=scope, n_sites=int(s.loc[yr, "n_sites"]), run=f"ratio_{yr}/{ar}", slope=rat,
                                  jk_lo=rat - tq * se, jk_hi=rat + tq * se))
    S = pd.concat([S.drop(columns="_jk"), pd.DataFrame(extra)], ignore_index=True)
    S.to_csv(RES / "effects_slopes.tsv", sep="\t", index=False)

    # sign agreement, matched on adult control abundance decile
    base = np.log2(N[sel_c].mean(axis=1) + pc)
    dec = pd.qcut(base, 10, labels=False, duplicates="drop")
    rows = []
    for setname, direction in (("lab_up", 1), ("lab_down", -1)):
        tm = SETS[setname].values
        cm = SETS["lab_ns"].values
        for r in RUNS:
            y = ys[r].values
            agree_t = (np.sign(y[tm]) == direction)
            # comparator: same direction fraction among lab_ns, reweighted to the target's decile mix
            w = pd.Series(dec[tm]).value_counts(normalize=True)
            fr_c = 0.0
            for d, wd in w.items():
                yc = y[cm & (dec == d).values]
                fr_c += wd * (np.sign(yc) == direction).mean()
            rows.append(dict(site_set=setname, run=r, n_sites=int(tm.sum()), frac_expected_sign=float(agree_t.mean()),
                             frac_expected_sign_ns_matched=float(fr_c), frac_zero=float((y[tm] == 0).mean()),
                             mean_y=float(y[tm].mean()), mean_y_ns=float(y[cm].mean())))
    G = pd.DataFrame(rows)
    G.to_csv(RES / "effects_signs.tsv", sep="\t", index=False)
    return S, G


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    for k, v in SETS.items():
        print(k, int(v.sum()))
    A = aggregate()
    print(A.to_string())
    S, G = per_site()
    print(S.to_string())
    print(G.to_string())
