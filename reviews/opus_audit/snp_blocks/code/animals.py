# research/reviews/opus_audit/snp_blocks/code/animals.py
"""Fingerprint libraries into animals from 1 Mb window dosages, then test window dosage against genotype.

Dosage per library and window: 0 (B6 state), 1 (het state), 2 (hom state), from call_blocks.py Viterbi
states. Windows with fewer than MIN_SHARED capped reads at the shared non-B6 sites that carry the dosage
evidence (k >= 6 of 11 classical strains; call_blocks.dose_ll) are set to missing for that library, so
Viterbi carry-over through site-poor windows (for example chr8:44-48) is never counted as a measurement.
(Revision after review: the first runs masked on reads at all union sites, MIN_READS = 20, which let
imputed windows through.) For identity, only confidently called windows are compared: B6 calls with het-vs-B6 log
likelihood < -CONF, non-B6 calls with het-vs-B6 > CONF and |hom-vs-het| > CONF. Two libraries are linked
into one putative animal when, over jointly confident windows, at least MIN_NONB6 are non-B6 in either,
at most MAXDISC have a different dosage and the discordant share of those non-B6 windows is <= LINK.
Linked libraries must also be compatible in metadata (same genotype label; same collection date and sex
when both are recorded). Validated on the 2024-01-03 trios (one control and one mutant animal on that
date, three antibodies each): 0-2 discordant windows of 42-81 non-B6 windows.
Association: one row per putative animal (dosage = depth-weighted consensus of its libraries), genotype
from the library labels (an animal with conflicting labels is reported, not used). Per window: Fisher's
exact test of carrier (dosage > 0) by genotype, and of homozygote by genotype; Mann-Whitney on dosage.
Usage: python animals.py <libraries.tsv> <windows.tsv.gz> <out_dir>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

MIN_SHARED = 10.0
CONF = 20.0
LINK = 0.10
MAXDISC = 3
MIN_NONB6 = 20
NPERM = 1000


def dose_of(state):
    return 0 if state == "B6" else (2 if state.startswith("hom") else 1)


def main(libs, wins, odir):
    odir = Path(odir)
    L = pd.read_csv(libs, sep="\t")
    W = pd.read_csv(wins, sep="\t")
    W["dose"] = W.state.map(dose_of).astype(float)
    W.loc[W.shared_site_reads < MIN_SHARED, "dose"] = np.nan
    D = W.pivot_table(index=["chrom", "mb"], columns="lib", values="dose", aggfunc="first")
    R = W.pivot_table(index=["chrom", "mb"], columns="lib", values="shared_site_reads", aggfunc="first")
    D = D[[c for c in L.lib if c in D.columns]]
    R = R.reindex(index=D.index, columns=D.columns)
    libs_ = list(D.columns)
    M = D.to_numpy()
    conf = ((W.state != "B6") & (W.het_vs_B6 > CONF) & (W.hom_vs_het.abs() > CONF)) | ((W.state == "B6") & (W.het_vs_B6 < -CONF))
    W["dose_conf"] = np.where(conf, W.dose, np.nan)
    Dc = W.pivot_table(index=["chrom", "mb"], columns="lib", values="dose_conf", aggfunc="first").reindex(columns=libs_)
    Mc = Dc.to_numpy()
    n = len(libs_)
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            ok = ~np.isnan(Mc[:, i]) & ~np.isnan(Mc[:, j])
            if ok.sum() == 0:
                continue
            a, b = Mc[ok, i], Mc[ok, j]
            nb = int(((a > 0) | (b > 0)).sum())
            dis = int((a != b).sum())
            dwin = [f"{c}:{m}" for (c, m), x in zip(Dc.index[ok], a != b) if x]
            rows.append(dict(lib1=libs_[i], lib2=libs_[j], joint_confident_windows=int(ok.sum()), nonB6_either=nb,
                             dose_discordant=dis, disc_frac_of_nonB6=dis / max(nb, 1),
                             carrier_discordant=int(((a > 0) != (b > 0)).sum()), discordant_windows=",".join(dwin[:12])))
    P = pd.DataFrame(rows).sort_values("disc_frac_of_nonB6")
    P.to_csv(odir / "pairwise_concordance.tsv", sep="\t", index=False, float_format="%.4g")
    # union-find on links
    parent = {l: l for l in libs_}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    meta0 = L.set_index("lib")

    def compatible(a, b):
        x, y = meta0.loc[a], meta0.loc[b]
        if x.genotype != y.genotype:
            return False
        for f in ["collection_date", "sex"]:
            if pd.notna(x[f]) and pd.notna(y[f]) and x[f] != y[f]:
                return False
        return True
    P["genetic_match"] = (P.nonB6_either >= MIN_NONB6) & (P.dose_discordant <= MAXDISC) & (P.disc_frac_of_nonB6 <= LINK)
    P["metadata_compatible"] = [compatible(a, b) for a, b in zip(P.lib1, P.lib2)]
    P.to_csv(odir / "pairwise_concordance.tsv", sep="\t", index=False, float_format="%.4g")
    for r in P.itertuples():
        if r.genetic_match and r.metadata_compatible:
            parent[find(r.lib1)] = find(r.lib2)
    groups = {}
    for l in libs_:
        groups.setdefault(find(l), []).append(l)
    meta = L.set_index("lib")
    arows = []
    for k, (root, members) in enumerate(sorted(groups.items(), key=lambda kv: kv[1][0])):
        gts = sorted(set(meta.loc[members, "genotype"]))
        arows.append(dict(animal=f"A{k+1:02d}", libraries=",".join(members), n_libraries=len(members),
                          genotype=gts[0] if len(gts) == 1 else "CONFLICT:" + "/".join(gts),
                          assays=",".join(sorted(set(meta.loc[members, "assay"]))),
                          collection_dates=",".join(sorted(set(meta.loc[members, "collection_date"].dropna().astype(str)))),
                          sexes=",".join(sorted(set(meta.loc[members, "sex"].dropna().astype(str)))),
                          nonB6_windows=int((np.nan_to_num(M[:, [libs_.index(m) for m in members]], nan=0) > 0).any(axis=1).sum())))
    A = pd.DataFrame(arows)
    A.to_csv(odir / "animals.tsv", sep="\t", index=False)
    lib2an = {m: r.animal for r in A.itertuples() for m in r.libraries.split(",")}
    # consensus dosage per animal: library with most reads in the window
    cons = {}
    for r in A.itertuples():
        idx = [libs_.index(m) for m in r.libraries.split(",")]
        Rm = R.to_numpy()[:, idx].copy()
        Mm = M[:, idx]
        Rm[np.isnan(Mm)] = -1
        best = Rm.argmax(1)
        v = Mm[np.arange(len(Mm)), best]
        v[Rm.max(1) < 0] = np.nan
        cons[r.animal] = v
    C = pd.DataFrame(cons, index=D.index)
    C.to_csv(odir / "animal_dosage.tsv.gz", sep="\t", float_format="%.0f")
    use = A[A.genotype.isin(["ctrl", "mut"])]
    gt = use.set_index("animal").genotype
    tests = []
    for (chrom, mb), row in C[use.animal].iterrows():
        v = row.dropna()
        if len(v) < 6:
            continue
        g = gt[v.index]
        mc, mm = v[g == "ctrl"], v[g == "mut"]
        if len(mc) < 2 or len(mm) < 2:
            continue
        car = [[int((mm > 0).sum()), int((mm == 0).sum())], [int((mc > 0).sum()), int((mc == 0).sum())]]
        hom = [[int((mm == 2).sum()), int((mm < 2).sum())], [int((mc == 2).sum()), int((mc < 2).sum())]]
        p_car = fisher_exact(car)[1]
        p_hom = fisher_exact(hom)[1]
        p_mw = mannwhitneyu(mm, mc).pvalue if (v.nunique() > 1) else 1.0
        tests.append(dict(chrom=chrom, mb=mb, n_mut=len(mm), n_ctrl=len(mc), mut_carriers=car[0][0], ctrl_carriers=car[1][0],
                          mut_hom=hom[0][0], ctrl_hom=hom[1][0], mean_dose_mut=float(mm.mean()), mean_dose_ctrl=float(mc.mean()),
                          p_carrier=p_car, p_hom=p_hom, p_mannwhitney=p_mw))
    T = pd.DataFrame(tests)
    # family-wise calibration: permute genotype labels across animals, record the minimum carrier-Fisher p
    rng = np.random.default_rng(20261219)
    Cu = C[use.animal]
    keyw = [(c, m) for c, m in zip(T.chrom, T.mb)]
    Csub = Cu.loc[keyw].to_numpy()
    labels = gt[use.animal].to_numpy()
    cache = {}

    def fp(tab):
        k = tuple(map(tuple, tab))
        if k not in cache:
            cache[k] = fisher_exact(tab)[1]
        return cache[k]
    minp = []
    for it in range(NPERM):
        lab = rng.permutation(labels)
        best = 1.0
        for row in Csub:
            ok = ~np.isnan(row)
            v, g = row[ok], lab[ok]
            mm, mc = v[g == "mut"], v[g == "ctrl"]
            if len(mm) < 2 or len(mc) < 2:
                continue
            pv = fp([[int((mm > 0).sum()), int((mm == 0).sum())], [int((mc > 0).sum()), int((mc == 0).sum())]])
            best = min(best, pv)
        minp.append(best)
    minp = np.array(minp)
    T["p_carrier_fwer_perm"] = [(1 + (minp <= x).sum()) / (1 + NPERM) for x in T.p_carrier]
    pd.DataFrame({"perm_min_p_carrier": minp}).to_csv(odir / "permutation_min_p.tsv", sep="\t", index=False)
    T.to_csv(odir / "window_genotype_tests.tsv.gz", sep="\t", index=False, float_format="%.4g")
    # per-cohort (assay) mutant-minus-control dosage, library level, for the contrasts actually used
    coh = []
    for assay, g in L[L.genotype.isin(["ctrl", "mut"])].groupby("assay"):
        cols = [c for c in g.lib if c in D.columns]
        mut = [c for c in cols if meta.loc[c, "genotype"] == "mut"]
        ctl = [c for c in cols if meta.loc[c, "genotype"] == "ctrl"]
        if not mut or not ctl:
            continue
        for (chrom, mb), row in D[cols].iterrows():
            vm, vc = row[mut].dropna(), row[ctl].dropna()
            if len(vm) < 1 or len(vc) < 1:
                continue
            coh.append(dict(assay=assay, chrom=chrom, mb=mb, n_mut=len(vm), n_ctrl=len(vc),
                            mut_carriers=int((vm > 0).sum()), ctrl_carriers=int((vc > 0).sum()),
                            dose_diff=float(vm.mean() - vc.mean())))
    pd.DataFrame(coh).to_csv(odir / "cohort_dose_differences.tsv.gz", sep="\t", index=False, float_format="%.3g")
    print(A.to_string())
    print(T.sort_values("p_mannwhitney").head(30).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
