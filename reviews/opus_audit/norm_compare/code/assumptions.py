# research/reviews/opus_audit/norm_compare/code/assumptions.py
"""Assumption checks that need more than the per-unit offsets.

1. Noise floor: same-date, same-genotype duplicate libraries (adult). For each method, the spread of a
   between duplicates, SD_dup = sqrt(mean(d^2) / 2). A per-nucleus factor that is real should not vary
   more between duplicate libraries of one genotype on one date than the genotype offset itself.
2. ESC null control: the four H3K36me2 libraries (calibrated KO-WT change +0.09 / -0.08).
3. ChIPseqSpikeInFree bin-size sensitivity (results/csif_binsize.tsv from csif_bins.R).
4. Which 100 kb windows set the background bound (M8, adult H2AK119ub, IgG1 shape): their readable
   fraction, their date-paired share change, and chemosensory/secretory gene-cluster content.
"""
import numpy as np
import pandas as pd

from config import ESC_SCALES, IGG, SCRATCH, UNIT
from methods import igg_1k, windows_100k

RES = UNIT / "results"
MAT = SCRATCH / "matrices"
GENES = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"


def duplicate_spread():
    A = pd.read_csv(RES / "library_scales.tsv", sep="\t", dtype={"unit": str})
    A = A[A.system == "adult"]
    methods = [c for c in A.columns if c.startswith("M")]
    S = pd.read_csv(RES / "genotype_offsets_by_unit.tsv", sep="\t", dtype={"unit": str})
    rows = []
    for mark, a in A.groupby("mark"):
        pairs = [g for _, g in a.groupby(["unit", "genotype"]) if len(g) == 2]
        for m in methods:
            if a[m].isna().all():
                continue
            d = np.array([g[m].iloc[0] - g[m].iloc[1] for g in pairs])
            s = S[(S.system == "adult") & (S.mark == mark) & (S.method == m)].S
            rows.append(dict(mark=mark, method=m, n_duplicate_pairs=len(d), sd_duplicate=np.sqrt(np.mean(d ** 2) / 2),
                             max_abs_duplicate_diff=np.abs(d).max(), mean_S=s.mean(), sd_S_across_dates=s.std(ddof=1)))
    D = pd.DataFrame(rows)
    D.to_csv(RES / "duplicate_spread.tsv", sep="\t", index=False)
    print(D.round(3).to_string(index=False))


def k36_null():
    A = pd.read_csv(RES / "library_scales_k36.tsv", sep="\t")
    sc = pd.read_csv(ESC_SCALES, sep="\t").set_index("title")
    A["a_true"] = np.log2(A.N.to_numpy() * sc.loc[A.name, "rx_factor"].to_numpy())
    rows = []
    for m in ["a_true"] + [c for c in A.columns if c.startswith("M")]:
        d = A.groupby(["unit", "genotype"])[m].mean().unstack()
        for u, s in (d["mut"] - d["ctrl"]).items():
            rows.append(dict(mark="H3K36me2", method=m, unit=u, S=s))
    B = pd.DataFrame(rows)
    T = B[B.method == "a_true"][["unit", "S"]].rename(columns={"S": "S_true"})
    B = B.merge(T, on="unit")
    B["error"] = B.S - B.S_true
    B.to_csv(RES / "esc_null_control_k36.tsv", sep="\t", index=False)
    print(B.pivot_table(index="method", columns="unit", values=["S", "error"]).round(3).to_string())


def csif_binsize():
    C = pd.read_csv(RES / "csif_binsize.tsv", sep="\t", dtype={"unit": str})
    rows = []
    for (system, mark, suffix, b), g in C.groupby(["system", "mark", "suffix", "bin"], dropna=False):
        d = g.groupby(["unit", "genotype"]).a.mean().unstack()
        for u, s in (d["mut"] - d["ctrl"]).items():
            rows.append(dict(system=system, mark=mark, suffix=suffix if isinstance(suffix, str) else "", bin=b,
                             unit=u, S=s, all_pass=bool((g.QC == "pass").all())))
    R = pd.DataFrame(rows)
    R.to_csv(RES / "csif_binsize_offsets.tsv", sep="\t", index=False)
    print(R.pivot_table(index=["system", "mark", "suffix", "unit"], columns="bin", values="S").round(3).to_string())


def m8_windows(q=0.01):
    lc = pd.read_csv(RES / "library_counts.tsv", sep="\t", dtype={"unit": str})
    lib = lc[(lc.system == "adult") & (lc.mark == "H2AK119ub")].reset_index(drop=True)
    M1k = np.load(MAT / "adult_H2AK119ub_bin1k.npy")
    bins1k = pd.read_csv(MAT / "adult_bins1k.tsv.gz", sep="\t")
    M100, rf100, w, k = windows_100k(bins1k, M1k)
    shape = np.bincount(w, weights=igg_1k(IGG["IgG1"], bins1k, "adult"), minlength=k)
    good = (rf100 >= 0.5) & (shape > np.quantile(shape[rf100 >= 0.5], 0.05))
    s = M100[:, good] / M100.sum(axis=1, keepdims=True)
    g = shape[good] / shape[good].sum()
    r = s / g
    thr = np.quantile(r, q, axis=1)
    setting = r <= thr[:, None]
    # date-paired share change per window
    L = np.log2(s + 1e-12)
    eff = []
    for u, sub in lib.groupby("unit"):
        mu = L[sub.index[sub.genotype == "mut"]].mean(axis=0)
        cu = L[sub.index[sub.genotype == "ctrl"]].mean(axis=0)
        eff.append(mu - cu)
    eff = np.mean(eff, axis=0)
    # window coordinates and chemosensory/secretory cluster genes
    chrom = bins1k.chrom.to_numpy()
    starts = bins1k.start.to_numpy()
    wid = np.flatnonzero(good)
    first = pd.DataFrame({"w": w, "chrom": chrom, "start": starts}).groupby("w").first()
    wc = first.loc[wid]
    genes = pd.read_csv(GENES, sep="\t")
    genes["chrom"] = "chr" + genes.Chromosome.astype(str)
    fam = genes[genes.Name.str.match(r"^(Olfr|Vmn1r|Vmn2r|Mup\d|Skint|Esp\d|Scgb|Klk1b|Defb|Obp|Tas2r)")]
    hit = np.zeros(len(wc), dtype=bool)
    for i, (c, st) in enumerate(zip(wc.chrom, wc.start)):
        ff = fam[(fam.chrom == c) & (fam.End > st) & (fam.Start < st + 100_000)]
        hit[i] = len(ff) > 0
    any_set = setting.any(axis=0)
    n_lib_set = setting.sum(axis=0)
    rows = [dict(group="all eligible windows", n=int(good.sum()), mean_rf=rf100[good].mean(),
                 frac_chemosensory=hit.mean(), mean_share_effect=eff.mean(), median_share_effect=np.median(eff)),
            dict(group=f"windows at or below the {q:g} quantile in >=1 library", n=int(any_set.sum()),
                 mean_rf=rf100[good][any_set].mean(), frac_chemosensory=hit[any_set].mean(),
                 mean_share_effect=eff[any_set].mean(), median_share_effect=np.median(eff[any_set])),
            dict(group=f"windows at or below the {q:g} quantile in >=6 libraries", n=int((n_lib_set >= 6).sum()),
                 mean_rf=rf100[good][n_lib_set >= 6].mean(), frac_chemosensory=hit[n_lib_set >= 6].mean(),
                 mean_share_effect=eff[n_lib_set >= 6].mean(), median_share_effect=np.median(eff[n_lib_set >= 6]))]
    W = pd.DataFrame(rows)
    W.to_csv(RES / "m8_bound_windows.tsv", sep="\t", index=False)
    top = wc.assign(n_libraries_setting=n_lib_set, share_effect=eff, chemosensory=hit)
    top[top.n_libraries_setting > 0].sort_values("n_libraries_setting", ascending=False).to_csv(
        RES / "m8_bound_windows_list.tsv", sep="\t", index=False)
    print(W.round(3).to_string(index=False))
    # bound per genotype as the quantile moves: shows the 0.5th -> 1st percentile jump
    qs = [0.001, 0.0025, 0.005, 0.0075, 0.01, 0.02, 0.05, 0.1]
    Q = np.quantile(r, qs, axis=1).T
    out = []
    for j, qq in enumerate(qs):
        a = -np.log2(Q[:, j])
        d = lib.assign(a=a).groupby(["unit", "genotype"]).a.mean().unstack()
        out.append(dict(q=qq, S_mean=(d["mut"] - d["ctrl"]).mean(), S_min=(d["mut"] - d["ctrl"]).min(),
                        S_max=(d["mut"] - d["ctrl"]).max()))
    P = pd.DataFrame(out)
    P.to_csv(RES / "m8_quantile_profile.tsv", sep="\t", index=False)
    print(P.round(3).to_string(index=False))


if __name__ == "__main__":
    print("== duplicate spread"); duplicate_spread()
    print("== ESC H3K36me2 null control"); k36_null()
    print("== M8 bound windows"); m8_windows()
