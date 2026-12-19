# research/reviews/opus_redteam/code/claim3_maps.py
"""Claim 3 attack: is the 1 Mb quiet-chromatin H2AK119ub map a genotype-linked background, sex,
mappability/copy-number, or signal-to-background artifact?

Inputs: per-library 1 Mb counts from count_all.py (scratch counts/), mismatch tables from mismatch_bins.py
(scratch mism/), the investigator's maps (for a reproduction check) and public metadata.
Map definition follows specific/code/regional_maps.py: per date, pooled mutant and pooled control quiet
counts per Mb, divided by the pooled readable totals, log2 ratio with +0.5 counts, minus that date's quiet
shift; bins with >=200 kb of quiet (label 0/1) sequence. Two quiet definitions: `quiet_excl` (Cre +
blacklist excluded, the investigator's) and `quiet` (nothing excluded, so the Cre block is visible).
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

S = Path("/data2/codex/work/scratch/opus/redteam")
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
INV = "/data2/codex/research/investigations/ub_composition/specific/results/regional_maps_1mb_by_date.tsv.gz"
DE = "/data2/codex/research/investigations/ub_composition/results/date_effects.tsv"
CHROMS = [f"chr{i}" for i in range(1, 20)]
MB = 1_000_000
BIN = 50
log = open(OUT / "claim3_log.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.write(s + "\n")


def meta():
    m = pd.read_csv(META, sep="\t", dtype=str)
    m = m[m.run_accession.isin([p.name[3:-7] for p in S.glob("counts/mb_*.tsv.gz")])].copy()
    m["mark"] = m.public_name.str.extract(r"^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3|H3K27me3Late)")[0]
    m["genotype"] = np.where(m.public_name.str.contains("Mut"), "mut", "ctrl")
    return m[["run_accession", "public_name", "mark", "genotype", "collection_date", "sex"]].rename(
        columns={"run_accession": "srr", "collection_date": "date"})


def quiet_bp():
    z = np.load(LABELS)
    excl = pd.concat([pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2]) for p in
                      ["/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",
                       "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed"]])
    rows = []
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        qm = (lab == 0) | (lab == 1)
        qx = qm.copy()
        for s, e in excl[excl[0] == c][[1, 2]].itertuples(index=False):
            qx[s // BIN:(e - 1) // BIN + 1] = False
        qxe = np.flatnonzero(qx) * BIN // MB
        q = np.flatnonzero(qm) * BIN // MB
        r = np.flatnonzero(lab != 7) * BIN // MB
        n = lab.size * BIN // MB + 1
        rows.append(pd.DataFrame({"chrom": c, "mb": np.arange(n), "quiet_bp": np.bincount(q, minlength=n)[:n] * BIN,
                                  "readable_bp": np.bincount(r, minlength=n)[:n] * BIN,
                                  "quiet_excl_bp": np.bincount(qxe, minlength=n)[:n] * BIN}))
    return pd.concat(rows).set_index(["chrom", "mb"])


def date_maps(C, M, tot, col, mark):
    """dict date -> Series of centred log2 mut/ctrl for one mark and count column."""
    out = {}
    mm = M[M.mark == mark]
    for d, dd in mm.groupby("date"):
        if set(dd.genotype) != {"mut", "ctrl"}:
            continue
        g = {}
        for gt in ("mut", "ctrl"):
            ids = list(dd[dd.genotype == gt].srr)
            g[gt] = (C.loc[:, (col, ids)].sum(axis=1), tot[ids].sum())
        m_, c_ = g["mut"][0], g["ctrl"][0]
        shift = np.log2((m_.sum() / g["mut"][1]) / (c_.sum() / g["ctrl"][1]))
        out[d] = np.log2(((m_ + 0.5) / g["mut"][1]) / ((c_ + 0.5) / g["ctrl"][1])) - shift
    return out


def main():
    M = meta()
    say("libraries", M.groupby(["mark", "genotype"]).size().to_dict())
    frames = []
    for s in M.srr:
        d = pd.read_csv(S / f"counts/mb_{s}.tsv.gz", sep="\t")
        frames.append(d.set_index(["chrom", "mb"]).drop(columns="srr"))
    C = pd.concat(frames, axis=1, keys=list(M.srr)).swaplevel(axis=1).sort_index(axis=1)
    tot = pd.Series({s: pd.read_csv(S / f"counts/tot_{s}.tsv", sep="\t").readable_total.iloc[0] for s in M.srr})
    Q = quiet_bp().reindex(C.index)
    keep_all = Q.quiet_bp >= 200_000          # for the unexcluded map (Cre block visible)
    keep = Q.quiet_excl_bp >= 200_000         # investigator's filter for the excluded map
    sex = M.drop_duplicates("date").set_index("date").sex  # per date (H2AK119ub dates are single-sex)

    # ---- 1. reproduce investigator's ub maps
    ub_ex = date_maps(C, M, tot, "quiet_excl", "H2AK119ubLate")
    ub_all = date_maps(C, M, tot, "quiet", "H2AK119ubLate")
    inv = pd.read_csv(INV, sep="\t")
    inv = inv[inv.mark == "H2AK119ubLate"].set_index(["date", "chrom", "mb"]).lr
    for d, s in ub_ex.items():
        x = pd.concat([s[keep], inv.loc[d]], axis=1, join="inner").dropna()
        say(f"reproduction {d}: r={x.corr().iloc[0, 1]:.4f} max|diff|={np.abs(x.iloc[:, 0] - x.iloc[:, 1]).max():.4f} n={len(x)}")
    W = pd.DataFrame(ub_all)[keep_all]
    We = pd.DataFrame(ub_ex)[keep]
    dates = list(W.columns)
    ubsex = {d: M[(M.mark == "H2AK119ubLate") & (M.date == d)].sex.unique().tolist() for d in dates}
    say("ub date sexes", ubsex)

    # ---- 2. chr8 (Math1-Cre linked) and chr14 (Bap1) neighbourhoods, unexcluded quiet
    rows = []
    for c, lo, hi in [("chr8", 20, 60), ("chr14", 20, 45)]:
        sub = W.loc[c].loc[lo:hi]
        for mb, r in sub.iterrows():  # noqa
            rows.append({"chrom": c, "mb": mb, **r.round(3).to_dict(), "mean": round(r.mean(), 3),
                         "quiet_bp": int(Q.loc[(c, mb), "quiet_bp"])})
    loc = pd.DataFrame(rows)
    loc.to_csv(OUT / "claim3_chr8_chr14_ub_map.tsv", sep="\t", index=False)
    mean_map = W.mean(axis=1)  # unexcluded quiet, all bins with >=200 kb quiet
    sd = mean_map.std()
    say(f"genome-wide sd of mean ub map {sd:.3f}")
    for c, a, b, lab in [("chr8", 30, 42, "Cre haplotype block 30-43"), ("chr8", 43, 49, "chr8 43-49"),
                         ("chr8", 49, 49, "Cre insertion 49 Mb bin"), ("chr8", 50, 60, "chr8 50-60"),
                         ("chr8", 20, 29, "chr8 20-29"), ("chr14", 26, 36, "chr14 26-36 (Bap1 ~31)")]:
        v = mean_map.loc[c].loc[a:b]
        say(f"{lab}: n={len(v)} mean={v.mean():+.3f} (z={v.mean() / sd:+.2f} per-bin sd units), per-date means "
            + ", ".join(f"{d}:{W.loc[c].loc[a:b][d].mean():+.3f}" for d in dates))

    # ---- 3. drop chr8 and chr14: between-date correlations, chromosome variance share
    drop = ~We.index.get_level_values(0).isin(["chr8", "chr14"])
    rr = []
    for a, b in itertools.combinations(dates, 2):
        rr.append({"a": a, "b": b, "r_all": pearsonr(We[a], We[b])[0],
                   "r_drop_chr8_chr14": pearsonr(We[a][drop], We[b][drop])[0],
                   "same_sex": ubsex[a] == ubsex[b]})
    R = pd.DataFrame(rr)
    say(R.round(3).to_string(index=False))
    R.to_csv(OUT / "claim3_date_correlations.tsv", sep="\t", index=False)
    emean = We.mean(axis=1)
    chrom_mean = emean.groupby(level=0).transform("mean")
    say(f"variance share of chromosome means in the mean ub map: {chrom_mean.var() / emean.var():.3f}")
    say("chromosome means: " + ", ".join(f"{c}:{v:+.3f}" for c, v in emean.groupby(level=0).mean().reindex(CHROMS).items()))
    # within-chromosome residual correlation between disjoint date pairs
    for a in [("2023-09-27", "2025-05-14"), ("2023-09-27", "2024-01-03"), ("2023-09-27", "2024-07-25")]:
        b = tuple(d for d in dates if d not in a)
        xa = We[list(a)].mean(axis=1); xb = We[list(b)].mean(axis=1)
        xa = xa - xa.groupby(level=0).transform("mean"); xb = xb - xb.groupby(level=0).transform("mean")
        say(f"within-chromosome map r, {'+'.join(a)} vs {'+'.join(b)}: {pearsonr(xa, xb)[0]:.3f}")

    # ---- 4. sex
    F = [d for d in dates if ubsex[d] == ["female"]]
    Mm = [d for d in dates if ubsex[d] == ["male"]]
    say("female dates", F, "male dates", Mm)
    D1 = We[F[0]] - We[Mm[0]]; D2 = We[F[1]] - We[Mm[1]]
    D3 = We[F[0]] - We[Mm[1]]; D4 = We[F[1]] - We[Mm[0]]
    say(f"sex-difference maps, disjoint pairings: r(F1-M1, F2-M2)={pearsonr(D1, D2)[0]:.3f}; r(F1-M2, F2-M1)={pearsonr(D3, D4)[0]:.3f}")
    # null: same construction with dates relabelled so 'sex' contrast is a non-sex partition
    for part in [(dates[0], dates[1]), (dates[0], dates[2])]:
        o = [d for d in dates if d not in part]
        a1 = We[part[0]] - We[o[0]]; a2 = We[part[1]] - We[o[1]]
        say(f"  non-sex partition {part} vs {tuple(o)}: r={pearsonr(a1, a2)[0]:.3f}")
    sexmap = (We[F].mean(axis=1) - We[Mm].mean(axis=1))
    say(f"sd of female-minus-male map {sexmap.std():.3f} vs sd of genotype map {We.mean(axis=1).std():.3f}")
    ext = sexmap.sort_values()
    say("most female-low bins: " + ", ".join(f"{c}:{m}({v:+.2f})" for (c, m), v in ext.head(8).items()))
    say("most female-high bins: " + ", ".join(f"{c}:{m}({v:+.2f})" for (c, m), v in ext.tail(8).items()))
    say(f"r(sex-difference map, genotype mean map) = {pearsonr(sexmap, We.mean(axis=1))[0]:.3f}")

    # ---- 5. mappability and CNV proxies
    ubl = M[M.mark == "H2AK119ubLate"]
    lowfrac = C.loc[:, ("lowq", list(M.srr))].sum(axis=1) / C.loc[:, ("all_anyq", list(M.srr))].sum(axis=1)
    lowfrac = lowfrac[keep]
    gm = We.mean(axis=1)
    say(f"Spearman(ub map, pooled MAPQ<30 fraction) = {spearmanr(gm, lowfrac)[0]:.3f}")
    # genotype difference in low-MAPQ fraction per Mb for ub, per date; and for all marks pooled
    cnv = {}
    for d, dd in ubl.groupby("date"):
        f = {}
        for gt in ("mut", "ctrl"):
            ids = list(dd[dd.genotype == gt].srr)
            f[gt] = (C.loc[:, ("lowq", ids)].sum(axis=1) + 0.5) / (C.loc[:, ("all_anyq", ids)].sum(axis=1) + 0.5)
        cnv[d] = np.log2(f["mut"] / f["ctrl"])[keep]
    CN = pd.DataFrame(cnv)
    CN = CN - CN.median()
    say("between-date r of genotype log2 ratio of MAPQ<30 fraction (CNV/mappability proxy): "
        + ", ".join(f"{a[:7]}~{b[:7]}:{pearsonr(CN[a], CN[b])[0]:.2f}" for a, b in itertools.combinations(dates, 2)))
    say(f"r(mean CNV proxy, ub map) = {pearsonr(CN.mean(axis=1), gm)[0]:.3f}")
    # all-mapq quiet-independent depth ratio (copy number would move all reads)
    dep = {}
    for d, dd in ubl.groupby("date"):
        x = {gt: C.loc[:, ("all_anyq", list(dd[dd.genotype == gt].srr))].sum(axis=1) for gt in ("mut", "ctrl")}
        dep[d] = np.log2((x["mut"] + 0.5) / (x["ctrl"] + 0.5))[keep]
    DP = pd.DataFrame(dep); DP = DP - DP.median()

    # ---- 6. cross-mark tabulation of extreme bins
    maps = {"ub": We}
    for mark, key in [("H3K27acLate", "ac"), ("H3K27me1Late", "me1"), ("H3K4me3", "k4")]:
        mm = date_maps(C, M, tot, "quiet_excl", mark)
        if mm:
            maps[key] = pd.DataFrame(mm)[keep]
    MM = pd.DataFrame({k: v.mean(axis=1) for k, v in maps.items()})
    MM["lowq_frac"] = lowfrac
    MM["cnv_proxy"] = CN.mean(axis=1)
    pct = MM.rank(pct=True)
    ext = pd.concat([MM.sort_values("ub").head(20), MM.sort_values("ub").tail(20)])
    ext = ext.join(pct.add_suffix("_pct"))
    ext.round(3).to_csv(OUT / "claim3_extreme_bins_cross_mark.tsv", sep="\t")
    say("extreme 20 loss / 20 gain bins, mean percentile of other marks (0.5 = typical):")
    for k in ["ac", "me1", "k4", "lowq_frac", "cnv_proxy"]:
        if f"{k}_pct" in ext:
            say(f"  {k}: loss bins {ext[f'{k}_pct'].iloc[:20].mean():.2f}, gain bins {ext[f'{k}_pct'].iloc[20:].mean():.2f}")

    # ---- 7. amplitude per date vs date-level phenotype strength
    de = pd.read_csv(DE, sep="\t")
    de = de[de.mark == "H2AK119ubLate"].set_index("date")
    amp = []
    for d in dates:
        others = We[[x for x in dates if x != d]].mean(axis=1)
        slope = np.polyfit(others, We[d], 1)[0]
        amp.append({"date": d, "slope_on_loo_mean": slope, "active_effect": de.loc[d, "active"],
                    "quiet_effect": de.loc[d, "quiet"], "me3_only": de.loc[d, "me3_only"]})
    A = pd.DataFrame(amp)
    say(A.round(3).to_string(index=False))
    A.to_csv(OUT / "claim3_amplitude_by_date.tsv", sep="\t", index=False)

    # ---- 8. two-component (signal + background) model with an external background proxy
    # control ub quiet density s, and background proxy u = pooled H3K4me3 quiet density (all libs), and
    # readable fraction; spline in each and their difference, fit on two dates, residual replication on the other two.
    def dens(mark, col="quiet_excl", gt=None):
        ids = list(M[(M.mark == mark) & ((M.genotype == gt) if gt else True)].srr)
        return np.log2((C.loc[:, (col, ids)].sum(axis=1)[keep] + 1) / tot[ids].sum() / Q.quiet_excl_bp[keep])

    def basis(v, k=6):
        knots = np.quantile(v, np.linspace(0, 1, k + 1)[1:-1])
        return np.column_stack([v] + [np.clip(v - t, 0, None) ** 3 for t in knots])

    feats = {"ctrl_ub": dens("H2AK119ubLate", gt="ctrl"), "k4_bg": dens("H3K4me3"), "me1": dens("H3K27me1Late"),
             "ac": dens("H3K27acLate"), "lowq": np.log2(lowfrac + 1e-4),
             "readable": np.log2(Q.readable_bp[keep] / MB + 1e-3)}
    fr = []
    for a in itertools.combinations(dates, 2):
        if dates[0] not in a:
            continue
        b = tuple(d for d in dates if d not in a)
        ya, yb = We[list(a)].mean(axis=1).to_numpy(), We[list(b)].mean(axis=1).to_numpy()
        for name, fl in [("ctrl_ub only", ["ctrl_ub"]), ("+k4 background", ["ctrl_ub", "k4_bg"]),
                         ("+k4 +lowq +readable", ["ctrl_ub", "k4_bg", "lowq", "readable"]),
                         ("+all marks +lowq +readable", ["ctrl_ub", "k4_bg", "me1", "ac", "lowq", "readable"])]:
            X = np.column_stack([np.ones(len(ya))] + [basis(feats[f].to_numpy()) for f in fl]
                                + ([basis((feats["ctrl_ub"] - feats["k4_bg"]).to_numpy())] if "k4_bg" in fl else []))
            ba, *_ = np.linalg.lstsq(X, ya, rcond=None)
            bb, *_ = np.linalg.lstsq(X, yb, rcond=None)
            ra, rb = ya - X @ ba, yb - X @ bb
            fr.append({"pair_a": "+".join(a), "features": name, "R2_a": 1 - ra.var() / ya.var(), "R2_b": 1 - rb.var() / yb.var(),
                       "r_resid": pearsonr(ra, rb)[0], "resid_sd": (ra.std() + rb.std()) / 2})
    FR = pd.DataFrame(fr)
    say(FR.round(3).to_string(index=False))
    FR.to_csv(OUT / "claim3_background_model.tsv", sep="\t", index=False)

    # ---- 9. mismatch (strain background) analysis
    mfiles = sorted(S.glob("mism/*.tsv"))
    if mfiles:
        mrows = []
        for f in mfiles:
            d = pd.read_csv(f, sep="\t")
            d["lib"] = f.stem
            mrows.append(d)
        X = pd.concat(mrows)
        X["genotype"] = np.where(X.lib.str.contains("Mut"), "mut", "ctrl")
        auto = X[X.chrom.isin(CHROMS)]
        rate = auto.groupby("lib").apply(lambda g: g.mism.sum() / g.bases.sum())
        say("library genome-wide mismatch rates (q>=30, trimmed): " + ", ".join(f"{k}:{v * 1e3:.2f}/kb" for k, v in rate.items()))
        X["exp"] = X.bases * X.lib.map(rate)
        P = X.groupby(["chrom", "mb", "genotype"])[["mism", "exp", "bases"]].sum().unstack("genotype")
        P = P[(P[("bases", "mut")] > 50_000) & (P[("bases", "ctrl")] > 50_000)]
        oe_m = (P[("mism", "mut")] + 1) / (P[("exp", "mut")] + 1)
        oe_c = (P[("mism", "ctrl")] + 1) / (P[("exp", "ctrl")] + 1)
        P["log2_oe_mut_vs_ctrl"] = np.log2(oe_m / oe_c)
        P["excess_mut_per_kb"] = (P[("mism", "mut")] - P[("exp", "mut")]) / P[("bases", "mut")] * 1e3
        P["excess_ctrl_per_kb"] = (P[("mism", "ctrl")] - P[("exp", "ctrl")]) / P[("bases", "ctrl")] * 1e3
        P["diff_excess_per_kb"] = P.excess_mut_per_kb - P.excess_ctrl_per_kb
        P.columns = ["_".join(c) if isinstance(c, tuple) and c[1] else (c[0] if isinstance(c, tuple) else c) for c in P.columns]
        P.to_csv(OUT / "claim3_mismatch_by_mb.tsv.gz", sep="\t")
        sdd = P.diff_excess_per_kb[P.index.get_level_values(0) != "chrX"].std()
        say(f"mismatch genotype difference per Mb: sd {sdd:.3f} per kb (autosomes)")
        for c, a, b, lab in [("chr8", 30, 42, "Cre haplotype block 30-43"), ("chr8", 43, 49, "chr8 43-49"),
                             ("chr8", 50, 60, "chr8 50-60"), ("chr8", 20, 29, "chr8 20-29"),
                             ("chr14", 26, 36, "chr14 26-36 (Bap1)"), ("chr7", 0, 30, "chr7 0-30 (Vmn/Olfr)"),
                             ("chr2", 85, 92, "chr2 85-92 (Olfr)"), ("chr4", 59, 62, "chr4 59-62 (Mup)")]:
            v = P.loc[c].loc[a:b]
            say(f"  {lab}: diff excess {v.diff_excess_per_kb.mean():+.3f}/kb (mut {v.excess_mut_per_kb.mean():+.3f}, "
                f"ctrl {v.excess_ctrl_per_kb.mean():+.3f}), log2 O/E mut/ctrl {v.log2_oe_mut_vs_ctrl.mean():+.3f}, n={len(v)}")
        top = P[P.index.get_level_values(0) != "chrX"].sort_values("diff_excess_per_kb")
        say("largest mutant-excess Mb bins: " + ", ".join(f"{c}:{m}({v:+.2f})" for (c, m), v in top.diff_excess_per_kb.tail(15).items()))
        say("largest control-excess Mb bins: " + ", ".join(f"{c}:{m}({v:+.2f})" for (c, m), v in top.diff_excess_per_kb.head(10).items()))
        # per-library chr8 block check
        blk = X[(X.chrom == "chr8") & X.mb.between(30, 42)].groupby("lib")[["mism", "exp"]].sum()
        blk["oe"] = blk.mism / blk.exp
        say("chr8:30-43 Mb observed/expected mismatches per library: " + ", ".join(f"{k}:{v:.2f}" for k, v in blk.oe.items()))
        j = P.diff_excess_per_kb.reindex(gm.index).dropna()
        say(f"r(mismatch genotype difference, ub map) over {len(j)} Mb bins = {pearsonr(j, gm.reindex(j.index))[0]:.3f}; "
            f"excluding chr8 {pearsonr(j[j.index.get_level_values(0) != 'chr8'], gm.reindex(j.index)[j.index.get_level_values(0) != 'chr8'])[0]:.3f}")
    MM.join(CN.add_prefix("cnv_")).join(DP.add_prefix("depth_")).round(4).to_csv(OUT / "claim3_mb_table.tsv.gz", sep="\t")
    log.close()


if __name__ == "__main__":
    main()
