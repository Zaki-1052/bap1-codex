# research/investigations/ub_composition/specific/code/density_check.py
"""Follow-up checks requested in review.

(a) Density strata again, after dropping quiet null windows whose span touches any DiffBind consensus
    peak (up/down/invariant); report n and the touching fraction per decile.
(b) Is the megabase quiet landscape the same phenomenon as the density gradient? Correlate the 1 Mb
    H2AK119ub mut/ctrl map on one date pair with 1 Mb control quiet density on the other pair.
(c) Gene content of the most extreme 1 Mb quiet bins, from GENCODE vM25 gene names (Olfr, Vmn, Ig genes).
Uses only saved tables; no fragment re-reading.
"""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import specific as S  # noqa: E402

RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")
GENES = Path("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
LIBSHARES = Path("/data2/codex/research/investigations/ub_composition/results/library_shares.tsv")


def lightweight_genome():
    sh = pd.read_csv(RES / "date_shifts.tsv", sep="\t")
    Nm, Nc = sh.N_mut.to_numpy(float), sh.N_ctrl.to_numpy(float)
    return SimpleNamespace(Nm=Nm, Nc=Nc, p=1.0 / ((Nm + Nc) / 2))


def part_a(G):
    ub = pd.read_csv(RES / "peaks_ubconsensus.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])
    ubm = S.merge(ub)
    pk = pd.read_csv(RES / "peaks_me3.tsv.gz", sep="\t", low_memory=False)
    rows = []
    for ref in ("q01", "local250"):
        P = pk[(pk["T"] >= 10) & ~pk.cre & ~np.isnan(S.offs(pk, ref)).any(1)].reset_index(drop=True)
        pid = set(np.flatnonzero(((pk["T"] >= 10) & ~pk.cre & ~np.isnan(S.offs(pk, ref)).any(1)).to_numpy()))
        nd = {}
        for kind in ("primary", "samewidth"):
            N = pd.read_csv(S.SCRATCH / f"null_v2_me3_{S.NULL_SPACE[ref]}_{kind}.tsv.gz", sep="\t")
            N = N[N.peak.isin(pid) & (N["T"] >= 10)]
            N = N[~np.isnan(S.offs(N, ref)).any(1)].reset_index(drop=True)
            N["touch_ub"] = S.overlaps(N.chrom, N.start, N.end, ubm)
            nd[f"{kind}_all"] = (N, np.ones(len(N)))
            Nc_ = N[~N.touch_ub].reset_index(drop=True)
            nd[f"{kind}_no_ub_peak"] = (Nc_, np.ones(len(Nc_)))
            # touching fraction per decile (per split, density from selection dates)
            for sel, held in S.splits():
                dens_p = (S.mc(P)[1][:, list(sel)].sum(1) / G.Nc[list(sel)].sum()) / (P.readable_bp.to_numpy() / 1000)
                edges = np.quantile(dens_p, np.linspace(0, 1, 11))
                edges[0], edges[-1] = -np.inf, np.inf
                dens_n = (S.mc(N)[1][:, list(sel)].sum(1) / G.Nc[list(sel)].sum()) / (N.readable_bp.to_numpy() / 1000)
                st = np.searchsorted(edges, dens_n, side="right") - 1
                for k in range(10):
                    m = st == k
                    rows.append(dict(ref=ref, null=kind, sel="+".join(S.DATES[i] for i in sel), decile=k,
                                     n=int(m.sum()), n_touch_ub=int((m & N.touch_ub.to_numpy()).sum())))
        dr = S.density_strata(G, P, nd, ref, dict(universe="me3", subset="me3_all", tmin=10))
        pd.DataFrame(dr).to_csv(RES / f"density_strata_ubpeak_check_{ref}.tsv", sep="\t", index=False)
    t = pd.DataFrame(rows)
    t.to_csv(RES / "density_null_ubpeak_touch.tsv", sep="\t", index=False)
    s = t.groupby(["ref", "null", "decile"]).agg(n=("n", "mean"), n_touch_ub=("n_touch_ub", "mean")).reset_index()
    s["frac_touch_ub"] = s.n_touch_ub / s.n.replace(0, np.nan)
    print("(a) null windows per density decile and fraction touching a DiffBind consensus peak (mean over splits)")
    print(s[s.ref == "q01"].round(3).to_string(index=False))
    for ref in ("q01", "local250"):
        d = pd.read_csv(RES / f"density_strata_ubpeak_check_{ref}.tsv", sep="\t").dropna(subset=["held_set_excess"])
        w = d.groupby(["set", "decile"]).agg(n=("n", "mean"), held=("held_set_excess", "mean"),
                                             held_min=("held_set_excess", "min"), held_max=("held_set_excess", "max")).reset_index()
        print(f"\n(a) held-out excess by decile, ref {ref}")
        print(w.pivot_table(index="decile", columns="set", values=["held", "n"]).round(3).to_string())
        w.to_csv(RES / f"density_strata_ubpeak_check_{ref}_summary.tsv", sep="\t", index=False)


def part_b():
    counts = pd.read_csv(S.SCRATCH / "regional_counts_1mb.tsv.gz", sep="\t")
    ls = pd.read_csv(LIBSHARES, sep="\t")
    ls = ls[ls.mark == "H2AK119ubLate"].set_index("srr")
    by = pd.read_csv(RES / "regional_maps_1mb_by_date.tsv.gz", sep="\t")
    by = by[(by.mark == "H2AK119ubLate") & (by.quiet_bp >= 200_000)]
    wide = by.pivot_table(index=["chrom", "mb"], columns="date", values="lr")
    qbp = by.drop_duplicates(["chrom", "mb"]).set_index(["chrom", "mb"]).quiet_bp
    ctrl = ls[ls.genotype == "ctrl"]
    rows = []
    for A, B in [(S.DATES[:2], S.DATES[2:]), (S.DATES[2:], S.DATES[:2]),
                 ([S.DATES[0], S.DATES[2]], [S.DATES[1], S.DATES[3]]), ([S.DATES[1], S.DATES[3]], [S.DATES[0], S.DATES[2]])]:
        ids = ctrl[ctrl.date.isin(A)].index
        c = counts[counts.srr.isin(ids)].groupby(["chrom", "mb"]).n.sum()
        dens = (c / ctrl.loc[ids, "readable_total"].sum()).reindex(qbp.index) / (qbp / 1e6)
        mapB = wide[B].mean(1)
        x = pd.concat({"dens": np.log2(dens), "map": mapB}, axis=1).replace([np.inf, -np.inf], np.nan).dropna()
        rows.append(dict(density_dates="+".join(A), map_dates="+".join(B), n_bins=len(x),
                         pearson=x.corr().iloc[0, 1], spearman=x.corr(method="spearman").iloc[0, 1]))
    r = pd.DataFrame(rows)
    r.to_csv(RES / "map_vs_density_1mb.tsv", sep="\t", index=False)
    print("\n(b) 1 Mb ub mut/ctrl map vs log2 control quiet density from the other date pair")
    print(r.round(3).to_string(index=False))


def part_c():
    g = pd.read_csv(GENES, sep="\t")
    g["chrom"] = "chr" + g["Chromosome"].astype(str)
    name = next(c for c in ("gene_name", "Name", "gene", "GeneName") if c in g.columns)
    by = pd.read_csv(RES / "regional_maps_1mb_by_date.tsv.gz", sep="\t")
    by = by[(by.mark == "H2AK119ubLate") & (by.quiet_bp >= 200_000)]
    m = by.groupby(["chrom", "mb"]).lr.mean().sort_values()
    ext = pd.concat([m.head(20).rename("lr").to_frame().assign(side="loss"),
                     m.tail(20).rename("lr").to_frame().assign(side="gain")]).reset_index()
    rows = []
    for r in ext.itertuples():
        s, e = r.mb * 1_000_000, (r.mb + 1) * 1_000_000
        gg = g[(g.chrom == r.chrom) & (g.End > s) & (g.Start < e)]
        nm = gg[name].astype(str)
        rows.append(dict(chrom=r.chrom, mb=r.mb, side=r.side, map_lr=round(r.lr, 3), n_genes=len(gg),
                         n_Olfr=int(nm.str.match(r"^Olfr").sum()), n_Vmn=int(nm.str.match(r"^Vmn").sum()),
                         n_Ig=int(nm.str.match(r"^Ig[hkl][vdjc]").sum()),
                         n_protein_coding=int((gg.get("gene_type", pd.Series(dtype=str)) == "protein_coding").sum()),
                         example_genes=",".join(nm.head(6))))
    t = pd.DataFrame(rows)
    t.to_csv(RES / "extreme_1mb_bins_genes.tsv", sep="\t", index=False)
    print("\n(c) gene content of the 20 most negative and 20 most positive 1 Mb quiet bins (date-mean map)")
    print(t.to_string(index=False))
    allg = by.drop_duplicates(["chrom", "mb"])
    print("genome-wide mean genes per analysed 1 Mb bin:", round(np.mean([((g.chrom == c) & (g.End > b * 1e6) & (g.Start < (b + 1) * 1e6)).sum()
                                                                      for c, b in allg[["chrom", "mb"]].sample(300, random_state=1).itertuples(index=False)]), 1))


if __name__ == "__main__":
    G = lightweight_genome()
    part_a(G)
    part_b()
    part_c()
