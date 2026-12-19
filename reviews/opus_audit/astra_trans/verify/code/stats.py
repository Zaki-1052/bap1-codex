# research/reviews/opus_audit/astra_trans/verify/code/stats.py
"""Preferences, contrasts and diagnostics from accumulate.py outputs (verifier, unit astra_trans).

Estimand (from trans.md Methods): for ordered trans pairs of valid bins i in a, j in b,
  O = sum C_ij f_i f_j ; M = sum_{a!=b} (sum_{i in a} f_i R_i^b)(sum_{j in b} f_j R_j^a) / T_ab ;
  U = sum_{a!=b} F_a F_b T_ab / (n_a n_b) ; preference = O/M.
One log2 preference per library; Welch-Satterthwaite t intervals; percent = 2^x - 1.

Usage: python -I stats.py ACC_DIR OUT_DIR
"""
import itertools
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

LIBS = [f"{age}/{g}_M{k}" for age in ("P13", "adult") for g in ("ctrl", "mut") for k in (1, 2, 3)]


def panel_quantities(d, sc, fa, fb, chrom, mask, nc):
    R = d[f"{sc}_R"]
    T = d[f"{sc}_T"]
    if np.any(np.tril(T) != 0):
        raise SystemExit("T has entries below the diagonal; chromosome order assumption broken")
    T = T + T.T
    # marginal consistency: sum_{i in a} R[i, b] == T[a, b]
    G = np.zeros((nc, nc))
    np.add.at(G, chrom[mask], R[mask])
    if not np.allclose(G, T, rtol=1e-9, atol=1e-6):
        raise SystemExit("row marginals do not recover chromosome-pair totals")
    Aa = np.zeros((nc, nc))
    np.add.at(Aa, chrom, fa[:, None] * R)
    Ab = np.zeros((nc, nc))
    np.add.at(Ab, chrom, fb[:, None] * R)
    off = ~np.eye(nc, dtype=bool) & (T > 0)
    M = np.sum((Aa * Ab.T)[off] / T[off])
    n = np.bincount(chrom[mask], minlength=nc).astype(float)
    Fa = np.bincount(chrom, fa, minlength=nc)
    Fb = np.bincount(chrom, fb, minlength=nc)
    with np.errstate(invalid="ignore", divide="ignore"):
        Ublk = np.outer(Fa, Fb) * T / np.outer(n, n)
    U = np.sum(Ublk[off])
    return M, U


def welch(groups):
    """groups: list of (sign, values). Returns estimate, low, high, df."""
    est = sum(s * np.mean(v) for s, v in groups)
    terms = [np.var(v, ddof=1) / len(v) for _, v in groups]
    se2 = sum(terms)
    df = se2 ** 2 / sum(t ** 2 / (len(v) - 1) for t, (_, v) in zip(terms, groups))
    q = stats.t.ppf(0.975, df)
    se = np.sqrt(se2)
    return est, est - q * se, est + q * se, df


def pct(x):
    return 100 * (2.0 ** x - 1)


def allocation_fraction(vals, is_mut):
    obs = vals[is_mut].mean() - vals[~is_mut].mean()
    hits = 0
    combos = list(itertools.combinations(range(len(vals)), int(is_mut.sum())))
    for c in combos:
        sel = np.zeros(len(vals), bool)
        sel[list(c)] = True
        d = vals[sel].mean() - vals[~sel].mean()
        hits += abs(d) >= abs(obs) - 1e-12
    return hits, len(combos)


def main():
    acc, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    m = np.load(os.path.join(acc, "mask.npz"))
    mask, chrom, names = m["mask"], m["chrom"], list(m["names"])
    nc = len(names)
    enh, gene = m["enh"] * mask, m["gene"] * mask
    start, end = m["start"], m["end"]
    rows = []
    for lib in LIBS:
        d = np.load(os.path.join(acc, lib.replace("/", "_") + ".npz"))
        age, rest = lib.split("/")
        geno = rest.split("_")[0]
        row = dict(library=lib, age=age, genotype=geno)
        for sc in ("raw", "bal"):
            for nm, fa, fb, Ok in (("enh", enh, enh, "O_enh"), ("gene", gene, gene, "O_gene"), ("cross", enh, gene, "O_cross")):
                # For cross, O_cross = sum over ordered trans pairs of f_i g_j C_ij (each unordered pixel
                # contributes f1 g2 + g1 f2), which matches M summed over ordered chromosome pairs.
                M, U = panel_quantities(d, sc, fa, fb, chrom, mask, nc)
                O = float(d[f"{sc}_{Ok}"])
                row[f"{sc}_{nm}_O"] = O
                row[f"{sc}_{nm}_M"] = M
                row[f"{sc}_{nm}_U"] = U
                row[f"{sc}_{nm}_pref"] = O / M
                row[f"{sc}_{nm}_uniform"] = O / U
            row[f"{sc}_vtrans"] = float(d[f"{sc}_vtrans"])
            row[f"{sc}_vcis"] = float(d[f"{sc}_vcis"])
        tot = float(d["total"])
        row["total"] = tot
        row["pixels"] = int(d["npix"])
        row["chrY_per_million"] = 1e6 * float(d["y_touch"]) / tot
        row["tf_all_autosomal"] = float(d["trans_auto"]) / (float(d["trans_auto"]) + float(d["cis_auto"]))
        row["tf_masked"] = row["raw_vtrans"] / (row["raw_vtrans"] + row["raw_vcis"])
        row["tf_masked_over_total"] = row["raw_vtrans"] / tot
        cov = d["cov"]
        full = (end - start) == 100000
        x = full & (chrom == names.index("chrX")) & (cov > 0)
        c19 = full & (chrom == names.index("chr19")) & (cov > 0)
        auto = full & np.isin(np.array(names)[chrom], [f"chr{i}" for i in range(1, 20)]) & (cov > 0)
        row["X_over_chr19_median"] = np.median(cov[x]) / np.median(cov[c19])
        row["X_over_autosome_median"] = np.median(cov[x]) / np.median(cov[auto])
        # masked-style X ratio: restrict to bins whose coverage is within fivefold of the autosomal median
        am = np.median(cov[auto])
        row["X_over_autosome_median_trimmed"] = np.median(cov[x & (cov > am / 5)]) / am
        rows.append(row)
    lib_df = pd.DataFrame(rows)
    lib_df.to_csv(os.path.join(out, "library_values.tsv"), sep="\t", index=False, float_format="%.10g")

    def vals(col, age, geno, drop=()):
        s = lib_df[(lib_df.age == age) & (lib_df.genotype == geno) & (~lib_df.library.isin(drop))]
        return np.log2(s[col].to_numpy())

    con = []
    for col in [c for c in lib_df.columns if c.endswith("_pref") or c.endswith("_uniform")]:
        for age in ("P13", "adult"):
            e, lo, hi, df = welch([(1, vals(col, age, "mut")), (-1, vals(col, age, "ctrl"))])
            sub = lib_df[lib_df.age == age]
            h, n = allocation_fraction(np.log2(sub[col].to_numpy()), (sub.genotype == "mut").to_numpy())
            con.append(dict(quantity=col, contrast=f"{age} mut vs ctrl", log2=e, pct=pct(e), lo=pct(lo), hi=pct(hi), df=df,
                            alloc=f"{h}/{n}", gm_before=2 ** vals(col, age, "ctrl").mean(), gm_after=2 ** vals(col, age, "mut").mean()))
        for geno in ("ctrl", "mut"):
            e, lo, hi, df = welch([(1, vals(col, "adult", geno)), (-1, vals(col, "P13", geno))])
            con.append(dict(quantity=col, contrast=f"{geno} adult vs P13", log2=e, pct=pct(e), lo=pct(lo), hi=pct(hi), df=df,
                            alloc="", gm_before=2 ** vals(col, "P13", geno).mean(), gm_after=2 ** vals(col, "adult", geno).mean()))
        e, lo, hi, df = welch([(1, vals(col, "adult", "mut")), (-1, vals(col, "P13", "mut")),
                               (-1, vals(col, "adult", "ctrl")), (1, vals(col, "P13", "ctrl"))])
        con.append(dict(quantity=col, contrast="interaction", log2=e, pct=pct(e), lo=pct(lo), hi=pct(hi), df=df, alloc="",
                        gm_before=np.nan, gm_after=np.nan))
        if col == "bal_enh_pref":
            e, lo, hi, df = welch([(1, vals(col, "P13", "mut", drop=("P13/mut_M3",))), (-1, vals(col, "P13", "ctrl"))])
            con.append(dict(quantity=col, contrast="P13 mut vs ctrl without P13/mut_M3", log2=e, pct=pct(e), lo=pct(lo), hi=pct(hi),
                            df=df, alloc="", gm_before=np.nan, gm_after=np.nan))
    cdf = pd.DataFrame(con)
    cdf.to_csv(os.path.join(out, "contrasts.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    show = cdf[cdf.quantity.isin(["bal_enh_pref", "raw_enh_pref", "bal_gene_pref", "bal_cross_pref", "raw_enh_uniform", "bal_enh_uniform"])]
    print(show.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print()
    print(lib_df[["library", "raw_enh_O", "raw_enh_U", "raw_enh_M", "raw_enh_pref", "raw_enh_uniform", "bal_enh_pref",
                  "bal_gene_pref", "chrY_per_million", "X_over_chr19_median", "X_over_autosome_median",
                  "X_over_autosome_median_trimmed", "tf_all_autosomal", "tf_masked", "tf_masked_over_total"]].to_string(
        index=False, float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    main()
