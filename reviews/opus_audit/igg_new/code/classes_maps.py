# research/reviews/opus_audit/igg_new/code/classes_maps.py
"""Task part 2: redo the O5 class-share analysis with the IgG negative-control bigWigs, independently of
investigations/ub_composition/code/igg_background.py, and add megabase and 10 kb comparisons.

Signal: 50 bp bin integrals (value x bp) from each bigWig (bwsum.bin_sums), on the O1 50 bp class labels.
Tracks: IgGnegCtrl1/2 (repos/new/igv) and the 12 plotted adult H2AK119ub tracks (genomewide_plots; percentile
scaled, but shares within a track are scale-free).

Outputs (results/):
  class_shares.tsv          per track x mask variant x class: signal, share of readable signal, territory share
  class_compare.tsv         IgG shape vs control/mutant H2AK119ub shares (fragment and coverage sources), enrichments
  b_bounds.tsv              b <= min_c s_c / g_c for every IgG track x H2AK119ub source x mask variant
  background_reference.tsv  domain signal per background read with the IgG shape; grid over b_ctrl, b_mut
  mb_table.tsv.gz           per 1 Mb: quiet and readable signal per track, quiet bp, readable bp, mean readable fraction
  correlations_10kb_1mb.tsv genome-wide track correlations at 10 kb and 1 Mb (readable bins)
Scratch: /data2/codex/work/scratch/opus_audit/igg_new/bins10kb.parquet
"""
import datetime
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import pearsonr, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bwsum import BIN, CHROMS, CLASSES, IGG, UB_TRACKS, bin_sums, load_labels  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/igg_new")
O1 = Path("/data2/codex/research/investigations/ub_composition/results")
EXCL = ["/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",
        "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed"]
MB = 1_000_000 // BIN
KB10 = 10_000 // BIN
R7 = CLASSES[:7]


def main():
    print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat(), flush=True)
    labels, rf = load_labels()
    sizes = {c: labels[c].size for c in CHROMS}
    off = np.concatenate([[0], np.cumsum([sizes[c] for c in CHROMS])])
    lab = np.concatenate([labels[c] for c in CHROMS])
    rfa = np.concatenate([rf[c] for c in CHROMS])
    excl = np.zeros(lab.size, dtype=bool)
    for p in EXCL:
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2])
        for c, s, e in b.itertuples(index=False):
            if c in sizes:
                excl[off[CHROMS.index(c)] + s // BIN: off[CHROMS.index(c)] + min((e - 1) // BIN + 1, sizes[c])] = True
    print("excluded bins (Cre artifact + lab blacklist):", int(excl.sum()), flush=True)
    tracks = {**IGG, **UB_TRACKS}
    sig = {}
    for name, path in tracks.items():
        bw = pyBigWig.open(path)
        sig[name] = np.concatenate([bin_sums(bw, c, sizes[c]) for c in CHROMS]).astype(np.float64)
        print(name, "autosomal sum", round(sig[name].sum()), "readable sum", round(sig[name][lab != 7].sum()), flush=True)
    readable = lab != 7
    variants = {"all_readable": readable, "no_blacklist_cre": readable & ~excl}
    caps = {n: np.quantile(v[readable & ~excl & (v > 0)], 0.9999) for n, v in sig.items()}
    terr_all = {}
    rows = []
    for vname in ["all_readable", "no_blacklist_cre", "no_blacklist_cre_capped"]:
        m = variants.get(vname, variants["no_blacklist_cre"])
        terr = np.bincount(lab[m], minlength=8)[:7].astype(float)
        terr_all[vname] = terr / terr.sum()
        for n, v in sig.items():
            x = np.minimum(v, caps[n]) if vname.endswith("capped") else v
            cs = np.bincount(lab[m], weights=x[m], minlength=8)[:7]
            for i, c in enumerate(R7):
                rows.append(dict(variant=vname, track=n, cls=c, signal=cs[i], share=cs[i] / cs.sum(),
                                 territory=terr_all[vname][i]))
    S = pd.DataFrame(rows)
    q = S[S.cls.isin(["quiet_inter", "quiet_genic"])].groupby(["variant", "track"])[["signal", "share", "territory"]].sum().reset_index()
    q["cls"] = "quiet"
    S = pd.concat([S, q], ignore_index=True)
    S["enrichment"] = S.share / S.territory
    S.to_csv(OUT / "class_shares.tsv", sep="\t", index=False)
    print("caps (99.99th pct of nonzero readable bins):", {k: round(v, 1) for k, v in caps.items()}, flush=True)

    # O5 reproduction check (all_readable)
    o5 = pd.read_csv(O1 / "igg_class_shares.tsv", sep="\t", index_col=0)
    mine = S[S.variant == "all_readable"].pivot(index="cls", columns="track", values="share")
    chk = pd.DataFrame({"O5_IgG_ctrl": o5.IgG_ctrl, "new_IgGnegCtrl1": mine.IgGnegCtrl1,
                        "O5_IgG_mut": o5.IgG_mut, "new_IgGnegCtrl2": mine.IgGnegCtrl2})
    chk["absdiff1"], chk["absdiff2"] = (chk.O5_IgG_ctrl - chk.new_IgGnegCtrl1).abs(), (chk.O5_IgG_mut - chk.new_IgGnegCtrl2).abs()
    print("\nO5 reproduction (shares over readable autosomal signal):\n", chk.round(5).to_string(), flush=True)
    chk.to_csv(OUT / "o5_reproduction.tsv", sep="\t")

    # H2AK119ub sources: fragment-midpoint shares (O1 library_shares) and coverage shares (plotted tracks)
    L = pd.read_csv(O1 / "library_shares.tsv", sep="\t", dtype={"date": str})
    L = L[L.mark == "H2AK119ubLate"]
    frag = {}
    for _, r in L.iterrows():
        s = pd.Series({c: r[f"s_{c}"] for c in R7})
        frag[f"frag_{r.public_name}"] = s / s.sum()
    comp, bounds, bref = [], [], []
    for vname in ["all_readable", "no_blacklist_cre", "no_blacklist_cre_capped"]:
        V = S[S.variant == vname].pivot(index="cls", columns="track", values="share").loc[R7]
        terr = pd.Series(terr_all[vname], index=R7)
        src = {}
        src["frag_ctrl_mean"] = pd.concat([frag[k] for k in frag if "Ctrl" in k], axis=1).mean(axis=1)
        src["frag_mut_mean"] = pd.concat([frag[k] for k in frag if "Mut" in k], axis=1).mean(axis=1)
        src["cov_ctrl_mean"] = V[[f"H2AK119ubCtrl{i}" for i in range(1, 7)]].mean(axis=1)
        src["cov_mut_mean"] = V[[f"H2AK119ubMut{i}" for i in range(1, 7)]].mean(axis=1)
        for k in frag:
            src[k] = frag[k]
        for i in range(1, 7):
            src[f"cov_H2AK119ubCtrl{i}"], src[f"cov_H2AK119ubMut{i}"] = V[f"H2AK119ubCtrl{i}"], V[f"H2AK119ubMut{i}"]
        for c in R7:
            comp.append(dict(variant=vname, cls=c, territory=terr[c], IgG1=V.loc[c, "IgGnegCtrl1"], IgG2=V.loc[c, "IgGnegCtrl2"],
                             IgG1_enrich=V.loc[c, "IgGnegCtrl1"] / terr[c], IgG2_enrich=V.loc[c, "IgGnegCtrl2"] / terr[c],
                             IgG2_vs_IgG1_log2=np.log2(V.loc[c, "IgGnegCtrl2"] / V.loc[c, "IgGnegCtrl1"]),
                             **{k: src[k][c] for k in ["frag_ctrl_mean", "frag_mut_mean", "cov_ctrl_mean", "cov_mut_mean"]},
                             ub_frag_ctrl_enrich=src["frag_ctrl_mean"][c] / terr[c], ub_cov_ctrl_enrich=src["cov_ctrl_mean"][c] / terr[c]))
        for g in ["IgGnegCtrl1", "IgGnegCtrl2", "territory"]:
            gs = terr if g == "territory" else V[g]
            for sname, s in src.items():
                ratio = s / gs
                bounds.append(dict(variant=vname, shape=g, source=sname, b_bound=ratio.min(), argmin=ratio.idxmin(),
                                   second=ratio.drop(ratio.idxmin()).min()))
            # pure-background reference: unmarked reads all background (b = s_quiet / g_quiet per genotype)
            for pair, (sc, sm) in {"frag": ("frag_ctrl_mean", "frag_mut_mean"), "cov": ("cov_ctrl_mean", "cov_mut_mean")}.items():
                gq = gs[["quiet_inter", "quiet_genic"]].sum()
                res = {}
                for lab_, sname in (("ctrl", sc), ("mut", sm)):
                    b = src[sname][["quiet_inter", "quiet_genic"]].sum() / gq
                    res[lab_] = (b, (src[sname]["me3_only"] - b * gs["me3_only"]) / b)
                bref.append(dict(variant=vname, shape=g, source=pair, b_ctrl_pure=res["ctrl"][0], b_mut_pure=res["mut"][0],
                                 dom_per_bg_ctrl=res["ctrl"][1], dom_per_bg_mut=res["mut"][1],
                                 log2_mut_over_ctrl=np.log2(res["mut"][1] / res["ctrl"][1]),
                                 first_term_at_b0=np.log2(src[sm]["me3_only"] / src[sc]["me3_only"])))
    C = pd.DataFrame(comp)
    C.to_csv(OUT / "class_compare.tsv", sep="\t", index=False)
    B = pd.DataFrame(bounds)
    B.to_csv(OUT / "b_bounds.tsv", sep="\t", index=False)
    BR = pd.DataFrame(bref)
    BR.to_csv(OUT / "background_reference.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print("\nclass comparison (all_readable):\n", C[C.variant == "all_readable"].round(4).to_string(index=False))
    print("\nclass comparison (no_blacklist_cre_capped):\n", C[C.variant == "no_blacklist_cre_capped"].round(4).to_string(index=False))
    print("\nb bounds (means):\n", B[B.source.str.endswith("mean")].round(4).to_string(index=False))
    print("\nb bounds over individual control libraries (min, max of the per-library bound):")
    ind = B[B.source.str.contains("Ctrl")]
    print(ind.assign(kind=np.where(ind.source.str.startswith("frag"), "frag", "cov")).groupby(["variant", "shape", "kind"]).b_bound.agg(["min", "median", "max"]).round(4).to_string())
    print("\npure-background reference:\n", BR.round(4).to_string(index=False))

    # general form: genotype change in domain signal per background read over a grid of b_ctrl, b_mut (IgG shapes, frag means)
    grid = []
    for vname in ["all_readable", "no_blacklist_cre_capped"]:
        V = S[S.variant == vname].pivot(index="cls", columns="track", values="share")
        sc = pd.concat([frag[k] for k in frag if "Ctrl" in k], axis=1).mean(axis=1)
        sm = pd.concat([frag[k] for k in frag if "Mut" in k], axis=1).mean(axis=1)
        for g in ["IgGnegCtrl1", "IgGnegCtrl2"]:
            gd = V.loc["me3_only", g]
            for bc in np.round(np.arange(0.0, 0.70, 0.1), 2):
                for bm in np.round(np.arange(0.0, 0.70, 0.1), 2):
                    if bc == 0 or bm == 0:
                        continue
                    nc, nm = sc["me3_only"] - bc * gd, sm["me3_only"] - bm * gd
                    if nc <= 0 or nm <= 0:
                        continue
                    grid.append(dict(variant=vname, shape=g, b_ctrl=bc, b_mut=bm,
                                     change_per_background=np.log2((nm / bm) / (nc / bc)),
                                     approx=np.log2(sm["me3_only"] / sc["me3_only"]) + np.log2(bc / bm)))
    G = pd.DataFrame(grid)
    G.to_csv(OUT / "background_grid.tsv", sep="\t", index=False)
    g1 = G[(G.variant == "all_readable") & (G["shape"] == "IgGnegCtrl1")]
    print("\nchange in domain signal per background read (IgGnegCtrl1 shape, frag means), rows b_ctrl, cols b_mut:\n",
          g1.pivot(index="b_ctrl", columns="b_mut", values="change_per_background").round(3).to_string())
    print("max |exact - (first term + log2(bc/bm))| over grid:", round((G.change_per_background - G.approx).abs().max(), 4))

    # megabase and 10 kb tables
    qmask = ((lab == 0) | (lab == 1)) & ~excl
    mbrows, kbrows = [], {}
    for ci, c in enumerate(CHROMS):
        a, e = off[ci], off[ci + 1]
        n = e - a
        mbi = np.arange(n) // MB
        kbi = np.arange(n) // KB10
        lq, lr = qmask[a:e], readable[a:e]
        d = {"chrom": c, "mb": np.arange(mbi.max() + 1),
             "quiet_bp": np.bincount(mbi[lq], minlength=mbi.max() + 1) * BIN,
             "readable_bp": np.bincount(mbi[lr], minlength=mbi.max() + 1) * BIN,
             "mean_rf": np.bincount(mbi, weights=rfa[a:e], minlength=mbi.max() + 1) / np.bincount(mbi, minlength=mbi.max() + 1)}
        k = {"chrom": np.full(kbi.max() + 1, c), "kb10": np.arange(kbi.max() + 1),
             "readable_bp": np.bincount(kbi[lr], minlength=kbi.max() + 1) * BIN}
        for name, v in sig.items():
            x = v[a:e]
            d[f"q_{name}"] = np.bincount(mbi[lq], weights=x[lq], minlength=mbi.max() + 1)
            d[f"r_{name}"] = np.bincount(mbi[lr], weights=x[lr], minlength=mbi.max() + 1)
            k[name] = np.bincount(kbi[lr], weights=x[lr], minlength=kbi.max() + 1)
        mbrows.append(pd.DataFrame(d))
        kbrows[c] = pd.DataFrame(k)
    MBT = pd.concat(mbrows, ignore_index=True)
    MBT.to_csv(OUT / "mb_table.tsv.gz", sep="\t", index=False)
    KB = pd.concat(kbrows.values(), ignore_index=True)
    KB.to_parquet(SCR / "bins10kb.parquet")
    # genome-wide correlations on readable bins (10 kb with >= 5 kb readable; 1 Mb with >= 300 kb readable)
    cor = []
    names = list(tracks)
    for scale, T, col, minbp in (("10kb", KB, None, 5000), ("1Mb", MBT, "r_", 300_000)):
        T = T[T.readable_bp >= minbp]
        X = {n: T[(col or "") + n].to_numpy() / T.readable_bp.to_numpy() for n in names}
        for i, a in enumerate(names[:2]):
            for b in names:
                if b == a or (b in names[:2] and names.index(b) < i):
                    continue
                xa, xb = X[a], X[b]
                ca, cb = np.quantile(xa, 0.999), np.quantile(xb, 0.999)
                cor.append(dict(scale=scale, a=a, b=b, n=len(xa), spearman=spearmanr(xa, xb)[0],
                                pearson_log1p_capped=pearsonr(np.log1p(np.minimum(xa, ca)), np.log1p(np.minimum(xb, cb)))[0]))
        # reference: correlation between two control H2AK119ub tracks
        for a, b in (("H2AK119ubCtrl1", "H2AK119ubCtrl2"), ("H2AK119ubCtrl1", "H2AK119ubMut1")):
            xa, xb = X[a], X[b]
            ca, cb = np.quantile(xa, 0.999), np.quantile(xb, 0.999)
            cor.append(dict(scale=scale, a=a, b=b, n=len(xa), spearman=spearmanr(xa, xb)[0],
                            pearson_log1p_capped=pearsonr(np.log1p(np.minimum(xa, ca)), np.log1p(np.minimum(xb, cb)))[0]))
    COR = pd.DataFrame(cor)
    COR.to_csv(OUT / "correlations_10kb_1mb.tsv", sep="\t", index=False)
    print("\ngenome-wide correlations (per readable bp):\n", COR.round(3).to_string(index=False))
    print("UTC done", datetime.datetime.now(datetime.timezone.utc).isoformat())


if __name__ == "__main__":
    main()
