# research/reviews/opus_audit/snp_blocks/verify/code/analyze_regional.py
"""Verifier analysis of the mpileup counts in chr8:28-75 Mb and chr14:28-35 Mb.

Pre-set rules (fixed before inspecting outputs):
  statistic   (a) shared11: alt fraction at sites ALT in all 11 classical MGP strains (REF in B6NJ/B10J, not N in
              lab reference). Window call: carrier if alt >= 0.15, B6 if < 0.05, else ambiguous; >= MIN reads.
              (b) k6 (added after (a) proved too sparse in chr8:44-55/59/61-67, a site-availability problem seen
              before looking at k6 outcomes): sites ALT in >= 6 of 11 classical strains; r = alt fraction divided
              by the het expectation 0.5*mean(k/11) over reads. carrier if r >= 0.4, B6 if r < 0.15, else
              ambiguous; >= MIN reads. Per-site depth capped at CAP=20 reads (scaled) for both.
              k6 is the primary statistic for the carrier tables; shared11 is reported alongside.
  animals     libraries collapsed with the auditor's animals.tsv grouping (the deepest library at the window).
  agreement   per animal at chr8:57 and 61 Mb, my carrier table within +-1 animal per cell of 22/25 vs 1/25.
Outputs in <out_dir>: window_calls.tsv.gz, chr8_carrier_tables.tsv, atacmut1_core.tsv, window49_detail.tsv,
bap1_129.tsv, b6nj_chr14.tsv, gap_44_49.tsv
Usage: python analyze_regional.py <scratch_dir> <out_dir> [k6|s11]  (outputs go to <out_dir>/<stat>/)
"""
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

CAP, MIN = 20.0, 20.0
STR = ["129S1_SvImJ", "129P2_OlaHsd", "129S5SvEvBrd", "FVB_NJ", "BALB_cJ", "DBA_2J", "CBA_J", "C3H_HeJ", "A_J", "AKR_J", "NOD_ShiLtJ", "C57BL_6NJ", "C57BL_10J"]
AUD = Path("/data2/codex/research/reviews/opus_audit/snp_blocks/results")

def log(*a):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), *a, flush=True)

def load(W, L):
    U = pd.read_parquet(W / "sites_v.parquet")
    U = U[((U.chrom == "chr8") & (U.pos1 > 28e6) & (U.pos1 <= 75e6)) | ((U.chrom == "chr14") & (U.pos1 > 28e6) & (U.pos1 <= 35e6))]
    U = U[~U.labN]
    parts = []
    for lib in L.lib:
        f = W / "pile_regional" / f"{lib}.tsv.gz"
        if not f.exists():
            raise FileNotFoundError(f)
        d = pd.read_csv(f, sep="\t")
        d["lib"] = lib
        parts.append(d)
    C = pd.concat(parts).merge(U, on=["chrom", "pos1"], how="inner")
    base = {"A": 0, "C": 1, "G": 2, "T": 3}
    M = C[["A", "C", "G", "T"]].to_numpy()
    ri = C.ref.map(base).to_numpy(); ai = C.alt.map(base).to_numpy()
    C["nref"] = M[np.arange(len(C)), ri]; C["nalt"] = M[np.arange(len(C)), ai]
    C["noth"] = M.sum(1) - C.nref - C.nalt
    C["n"] = C.nref + C.nalt
    return C, U

def call(a, n):
    if n < MIN:
        return "unmeasured"
    f = a / n
    return "carrier" if f >= 0.15 else ("B6" if f < 0.05 else "ambiguous")

def main(W, out):
    W, out = Path(W), Path(out)
    L = pd.read_csv(AUD / "libraries.tsv", sep="\t")
    An = pd.read_csv(AUD / "animals.tsv", sep="\t")
    lib2an = {l: r.animal for r in An.itertuples() for l in r.libraries.split(",")}
    gt = dict(zip(L.lib, L.genotype))
    C, U = load(W, L)
    STAT = sys.argv[3] if len(sys.argv) > 3 else "k6"
    if STAT == "s11":
        sh = C[(C.n_classical == 11) & ~C.b6sub_alt & (C.n > 0)].copy()
    else:
        sh = C[(C.n_classical >= 6) & ~C.b6sub_alt & (C.n > 0)].copy()
    out = out / STAT
    out.mkdir(exist_ok=True)
    sc = np.minimum(1.0, CAP / sh.n)
    sh["a"] = sh.nalt * sc; sh["nn"] = sh.n * sc
    sh["nq"] = sh.nn * sh.n_classical / 11.0
    sh["mb"] = (sh.pos1 - 1) // 1_000_000
    Wd = sh.groupby(["lib", "chrom", "mb"])[["a", "nn", "nq", "nalt", "n"]].sum().reset_index()
    Wd["alt_frac"] = Wd.a / Wd.nn
    Wd["het_expect"] = 0.5 * Wd.nq / Wd.nn
    Wd["r"] = Wd.alt_frac / Wd.het_expect
    if STAT == "s11":
        Wd["call"] = [call(a, n) for a, n in zip(Wd.a, Wd.nn)]
    else:
        Wd["call"] = ["unmeasured" if n < MIN else ("carrier" if r >= 0.4 else ("B6" if r < 0.15 else "ambiguous")) for r, n in zip(Wd.r, Wd.nn)]
    Wd["genotype"] = Wd.lib.map(gt); Wd["animal"] = Wd.lib.map(lib2an)
    Wd.to_csv(out / "window_calls.tsv.gz", sep="\t", index=False, float_format="%.4g")
    # --- per-animal carrier tables on chr8
    rows = []
    for mb in range(28, 75):
        x = Wd[(Wd.chrom == "chr8") & (Wd.mb == mb) & Wd.genotype.isin(["ctrl", "mut"]) & (Wd.call != "unmeasured")]
        x = x.sort_values("nn", ascending=False).drop_duplicates("animal")
        r = dict(mb=mb)
        for g in ["mut", "ctrl"]:
            y = x[x.genotype == g]
            r[f"{g}_carrier"] = int((y.call == "carrier").sum()); r[f"{g}_B6"] = int((y.call == "B6").sum())
            r[f"{g}_ambig"] = int((y.call == "ambiguous").sum())
            r[f"{g}_ambig_libs"] = ",".join(y[y.call == "ambiguous"].lib)
        r["mut_B6_libs"] = ",".join(x[(x.genotype == "mut") & (x.call == "B6")].lib)
        r["ctrl_carrier_libs"] = ",".join(x[(x.genotype == "ctrl") & (x.call == "carrier")].lib)
        a, b = r["mut_carrier"], r["mut_B6"] + r["mut_ambig"]
        c, d = r["ctrl_carrier"], r["ctrl_B6"] + r["ctrl_ambig"]
        r["fisher_p_ambig_as_noncarrier"] = fisher_exact([[a, b], [c, d]])[1] if (a + b) and (c + d) else np.nan
        r["fisher_p_ambig_dropped"] = fisher_exact([[a, r["mut_B6"]], [c, r["ctrl_B6"]]])[1] if (a + r["mut_B6"]) and (c + r["ctrl_B6"]) else np.nan
        rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(out / "chr8_carrier_tables.tsv", sep="\t", index=False, float_format="%.3g")
    log("chr8 per-animal carrier tables\n" + T.drop(columns=["mut_ambig_libs", "ctrl_ambig_libs"]).to_string())
    # --- library-level agreement with the auditor's dosage calls on chr8 30-72
    AW = pd.read_csv(AUD / "windows.tsv.gz", sep="\t", usecols=["lib", "chrom", "mb", "dose", "shared_site_reads", "shared_site_alt_frac"])
    AW = AW[(AW.chrom == "chr8") & (AW.mb >= 30) & (AW.mb < 72) & (AW.shared_site_reads >= 10)]
    J = Wd[(Wd.chrom == "chr8")].merge(AW, on=["lib", "chrom", "mb"])
    J = J[J.call.isin(["carrier", "B6"])]
    J["mine_carrier"] = J.call == "carrier"; J["aud_carrier"] = J.dose > 0
    agree = (J.mine_carrier == J.aud_carrier).mean()
    dis = J[J.mine_carrier != J.aud_carrier]
    log(f"library-window agreement chr8:30-72 (both measured, my call not ambiguous): {agree:.4f} of {len(J)}; discordant:\n"
        + dis[["lib", "mb", "alt_frac", "nn", "dose", "shared_site_alt_frac", "shared_site_reads"]].to_string())
    amb = Wd[(Wd.chrom == "chr8") & (Wd.call == "ambiguous")]
    log("ambiguous chr8 library-windows by lib:", amb.lib.value_counts().to_dict())
    # --- ATACmut1 core
    rows = []
    for a, b in [(49, 52), (54, 58), (58, 62), (64, 69), (34, 37), (62, 64), (69, 72)]:
        x = sh[(sh.chrom == "chr8") & (sh.mb >= a) & (sh.mb < b)]
        r = dict(interval=f"chr8:{a}-{b}")
        g = x.groupby("lib")[["a", "nn", "nq", "nalt", "n"]].sum()
        g["f"] = g.a / g.nn
        g = g.reindex([f"ATACmut{i}" for i in range(1, 7)] + [f"ATACctrl{i}" for i in range(1, 7)])
        r["het_expect_mut2_6"] = 0.5 * g.nq.iloc[1:6].sum() / g.nn.iloc[1:6].sum()
        r["ATACmut1"] = g.f.get("ATACmut1", np.nan); r["ATACmut1_reads"] = g.n.get("ATACmut1", np.nan)
        o = g.loc[[f"ATACmut{i}" for i in range(2, 7)]]
        r["ATACmut2_6_pooled"] = o.a.sum() / o.nn.sum(); r["ATACmut2_6_each"] = ",".join(f"{v:.3f}" for v in o.f)
        cc = g.loc[[f"ATACctrl{i}" for i in range(1, 7)]]
        r["ATACctrl_each"] = ",".join(f"{v:.3f}" for v in cc.f)
        r["ratio_mut1_to_mut2_6"] = r["ATACmut1"] / r["ATACmut2_6_pooled"]
        rows.append(r)
    A1 = pd.DataFrame(rows); A1.to_csv(out / "atacmut1_core.tsv", sep="\t", index=False, float_format="%.4g")
    log("ATACmut1 core\n" + A1.to_string())
    # --- window 49 detail: proximal / distal of the lab insertion coordinates
    rows = []
    for lab_, lo, hi in [("49.00-49.66", 49_000_000, 49_660_000), ("49.835-50.00", 49_835_000, 50_000_000), ("50-51", 50e6, 51e6)]:
        x = sh[(sh.chrom == "chr8") & (sh.pos1 > lo) & (sh.pos1 <= hi)]
        g = x.groupby("lib")[["a", "nn", "nq", "nalt", "n"]].sum()
        g["f"] = g.a / g.nn
        for lib, r in g.iterrows():
            rows.append(dict(segment=lab_, lib=lib, genotype=gt[lib], alt=int(r.nalt), reads=int(r.n), alt_frac_capped=r.f))
    D49 = pd.DataFrame(rows, columns=["segment", "lib", "genotype", "alt", "reads", "alt_frac_capped"])
    D49.to_csv(out / "window49_detail.tsv", sep="\t", index=False, float_format="%.4g")
    pv = D49.pivot_table(index="lib", columns="segment", values="alt_frac_capped")
    pv["genotype"] = pv.index.map(gt)
    log("window 49 detail (alt fraction)\n" + pv.sort_values("genotype").round(3).to_string())
    # --- Bap1 129-informative sites
    b129 = sum(1 << STR.index(s) for s in ["129S1_SvImJ", "129P2_OlaHsd", "129S5SvEvBrd"])
    x = C[(C.chrom == "chr14") & (C.pos1 > 30e6) & (C.pos1 <= 32e6) & ((C["mask"] & b129) > 0) & ~C.b6sub_alt & (C.n > 0)]
    B = x.groupby("lib")[["nalt", "n"]].sum().assign(sites=x.groupby("lib").size())
    B["genotype"] = B.index.map(gt)
    B.to_csv(out / "bap1_129.tsv", sep="\t")
    nsite = ((U.chrom == "chr14") & (U.pos1 > 30e6) & (U.pos1 <= 32e6) & ((U["mask"] & b129) > 0) & ~U.b6sub_alt).sum()
    log(f"Bap1 chr14:30-32 129-informative usable sites {nsite}; sites with reads {x.pos1.nunique()}; total ALT {int(B.nalt.sum())} of {int(B.n.sum())} reads;"
        f" per-library reads median {B.n.median():.0f} min {B.n.min()} ({B.n.idxmin()}); libraries with any ALT: {B[B.nalt > 0].nalt.to_dict()}")
    # --- B6NJ private sites on chr14:28-35
    x = C[(C.chrom == "chr14") & (C["mask"] == (1 << STR.index("C57BL_6NJ"))) & (C.n > 0) & (C.pos1 > 28e6) & (C.pos1 < 35e6)]
    x = x.assign(genotype=x.lib.map(gt))
    N = x.groupby(["pos1", "genotype"])[["nalt", "nref"]].sum().unstack(fill_value=0)
    N.to_csv(out / "b6nj_chr14.tsv", sep="\t")
    gsum = x.groupby("genotype")[["nalt", "nref"]].sum()
    log("B6NJ-private chr14:28-35 per site (alt/ref by genotype)\n" + N.to_string() + "\nby genotype\n" + gsum.to_string()
        + f"\nlibraries with reads by genotype: {x.groupby('genotype').lib.nunique().to_dict()}")
    # --- chr8:44-49 gap: pooled genotype alt fraction at all usable union sites, by number of classical ALT strains
    x = C[(C.chrom == "chr8") & (C.pos1 > 44e6) & (C.pos1 <= 49e6) & (C.n > 0)].copy()
    x["genotype"] = x.lib.map(gt)
    x["cls"] = pd.cut(x.n_classical, [-1, 0, 2, 5, 11], labels=["0 (B6sub only)", "1-2", "3-5", "6-11"])
    G = x.groupby(["cls", "genotype"], observed=True)[["nalt", "n"]].sum()
    G["alt_frac"] = G.nalt / G.n
    G = G.join(x.groupby(["cls", "genotype"], observed=True).pos1.nunique().rename("sites"))
    G.to_csv(out / "gap_44_49.tsv", sep="\t")
    log("chr8:44-49 Mb pooled alt fraction by classical-ALT class and genotype\n" + G.to_string())
    # strain-private signal in the gap among mutants
    rows = []
    for k, s in enumerate(STR[:11]):
        y = x[x["mask"] == (1 << k)]
        for g, yy in y.groupby("genotype"):
            rows.append(dict(strain=s, genotype=g, sites=yy.pos1.nunique(), alt=int(yy.nalt.sum()), reads=int(yy.n.sum())))
    P = pd.DataFrame(rows)
    P.to_csv(out / "gap_44_49_private.tsv", sep="\t", index=False)
    log("chr8:44-49 strain-private sites\n" + P.pivot_table(index="strain", columns="genotype", values=["alt", "reads"]).to_string())

if __name__ == "__main__":
    main(*sys.argv[1:3])
