# research/reviews/opus_audit/snp_blocks/code/stats.py
"""All summary numbers quoted in README.md that are not printed by another script.

Writes results/readme_stats.txt (human-readable) plus small TSVs:
  1. non-B6 extent per library by depth class (windows masked as in animals.py: < 10 shared-site reads);
  2. block allele fractions (hom / het, >= 500 donor-site reads) and donor-strain counts;
  3. background alt rate in B6-state windows and non-REF/non-ALT base rate per library;
  4. B6N-private sites: by genotype, per chromosome, chr8:40-70 Mb and per site near Bap1 (chr14:26-37 Mb);
  5. power at Bap1: 129-informative sites and reads per library in chr14:30-32 Mb, shared-site reads in
     windows chr14:30 and 31, and the carrier status there;
  6. Cre reads per million autosomal reads (adds column to flox_cre_atac.tsv from sex_idxstats.tsv);
  7. genetic identity matches that cross genotype labels (should be none if labels and fingerprints agree).
Usage: python stats.py <sites.npz> <counts_dir> <results_dir>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

MIN_SHARED = 10.0


def main(sites, cdir, R):
    R = Path(R)
    out = []
    say = lambda *a: out.append(" ".join(str(x) for x in a))
    S = np.load(sites)
    strains = list(S["strains"])
    chroms = list(S["chrom"])
    L = pd.read_csv(R / "libraries.tsv", sep="\t").set_index("lib")
    W = pd.read_csv(R / "windows.tsv.gz", sep="\t")
    W = W[W.chrom != "chrX"].copy()
    W.loc[W.shared_site_reads < MIN_SHARED, "dose"] = np.nan
    # 1. extents
    ext = pd.DataFrame({"nonB6_mb": (W.dose > 0).groupby(W.lib).sum(), "hom_mb": (W.dose == 2).groupby(W.lib).sum(),
                        "measured_mb": W.dose.notna().groupby(W.lib).sum()})
    ext["depth"] = L.depth.reindex(ext.index)
    ext["assay"] = L.assay.reindex(ext.index)
    ext.to_csv(R / "nonB6_extent_by_library.tsv", sep="\t")
    for name, sel in [("full-depth colony", (ext.depth == "full") & (ext.assay != "DevWT_H2AK119ub")),
                      ("subsampled colony", ext.depth == "subsampled"), ("DevWT", ext.assay == "DevWT_H2AK119ub")]:
        e = ext[sel]
        say(f"[1] {name}: n={len(e)} non-B6 Mb median {e.nonB6_mb.median():.0f} range {e.nonB6_mb.min()}-{e.nonB6_mb.max()};"
            f" hom Mb median {e.hom_mb.median():.0f}; measured Mb median {e.measured_mb.median():.0f}")
    # 2. blocks
    B = pd.read_csv(R / "blocks.tsv", sep="\t")
    B = B[B.chrom != "chrX"]
    for st in ["hom", "het"]:
        b = B[(B.state == st) & (B.reads_donor_sites >= 500)]
        q = b.alt_frac.quantile([0.1, 0.5, 0.9]).round(3).tolist()
        o = b.offdonor_alt_frac.quantile([0.1, 0.5, 0.9]).round(4).tolist()
        say(f"[2] {st} blocks >=500 donor reads: n={len(b)} alt frac p10/p50/p90 {q}; off-donor p10/p50/p90 {o}")
    say(f"[2] autosomal blocks {len(B)} in {B.lib.nunique()} libraries; median {B.n_windows.median()} Mb; main-donor read share median {B.main_donor_read_share.median():.2f}")
    say("[2] main donor counts: " + "; ".join(f"{k}:{v}" for k, v in B.main_donor.value_counts().head(12).items()))
    # 3. background
    Wb = W[W.state == "B6"]
    bg = (Wb.shared_site_alt_frac * Wb.shared_site_reads).groupby(Wb.lib).sum() / Wb.shared_site_reads.groupby(Wb.lib).sum()
    keep = ~S["labN"] & ~S["refsus"]
    oth = {}
    for lib in L.index:
        d = np.load(Path(cdir) / f"{lib}.npz")
        ok = keep[d["idx"]]
        r, a, o = d["ref"][ok].sum(), d["alt"][ok].sum(), d["oth"][ok].sum()
        oth[lib] = o / (r + a + o)
    BG = pd.DataFrame({"b6window_shared_alt": bg, "other_base_rate": pd.Series(oth)})
    BG.to_csv(R / "background_by_library.tsv", sep="\t", float_format="%.5g")
    me1 = BG[BG.index.str.startswith("H3K27me1")]
    rest = BG[~BG.index.str.startswith("H3K27me1") & (BG.index != "ATACmut1")]
    say(f"[3] B6-window shared-site alt: me1 {me1.b6window_shared_alt.min():.4f}-{me1.b6window_shared_alt.max():.4f};"
        f" others (excl. ATACmut1) {rest.b6window_shared_alt.min():.5f}-{rest.b6window_shared_alt.max():.5f}; ATACmut1 {BG.loc['ATACmut1','b6window_shared_alt']:.5f}")
    say(f"[3] other-base rate: me1 {me1.other_base_rate.min():.5f}-{me1.other_base_rate.max():.5f}; all {BG.other_base_rate.min():.5f}-{BG.other_base_rate.max():.5f}")
    # 4. B6N
    b6n = np.uint16(1 << strains.index("C57BL_6NJ"))
    priv = (S["mask"] == b6n) & ~S["labN"]
    say(f"[4] B6NJ-private sites (not lab-N): {int(priv.sum())} of {int((S['mask'] == b6n).sum())}")
    P = pd.read_csv(R / "b6n_private_sites_by_library.tsv", sep="\t")
    for g, d in P.groupby("genotype"):
        say(f"[4] B6N alt frac {g}: n={len(d)} mean {d.alt_frac.mean():.3f} range {d.alt_frac.min():.3f}-{d.alt_frac.max():.3f}")
    c, m = P[P.genotype == "ctrl"].alt_frac, P[P.genotype == "mut"].alt_frac
    say(f"[4] B6N ctrl vs mut Mann-Whitney p {mannwhitneyu(m, c).pvalue:.3f} (libraries, not animals)")
    near = priv & (S["ci"] == chroms.index("chr14")) & (S["pos0"] >= 26_000_000) & (S["pos0"] < 37_000_000)
    idx_near = np.flatnonzero(near)
    rows = []
    for lib in L.index:
        if L.loc[lib, "genotype"] not in ("ctrl", "mut", "wt_development"):
            continue
        d = np.load(Path(cdir) / f"{lib}.npz")
        pos = {i: k for k, i in enumerate(d["idx"])}
        for i in idx_near:
            k = pos.get(i)
            if k is not None and d["ref"][k] + d["alt"][k] > 0:
                rows.append(dict(lib=lib, genotype=L.loc[lib, "genotype"], pos=int(S["pos0"][i]) + 1,
                                 ref=int(d["ref"][k]), alt=int(d["alt"][k])))
    N = pd.DataFrame(rows)
    N.to_csv(R / "b6n_sites_near_bap1.tsv", sep="\t", index=False)
    say(f"[4] B6N-private sites in chr14:26-37 Mb: {len(idx_near)}; with reads in any library: {N.pos.nunique()}")
    ps = N.groupby(["pos", "genotype"])[["ref", "alt"]].sum().unstack(fill_value=0)
    say("[4] per-site pooled ALT/REF near Bap1 (genotype: alt/ref):")
    for pos, r in ps.iterrows():
        say("     ", pos, "; ".join(f"{g}:{int(r[('alt', g)])}/{int(r[('ref', g)])}" for g in ["ctrl", "mut", "wt_development"] if ("alt", g) in r.index))
    nb = N[(N.pos > 28_000_000) & (N.pos < 35_000_000)].groupby(["genotype", "lib"])[["ref", "alt"]].sum()
    for g, d in nb.groupby(level=0):
        say(f"[4] chr14:28-35 Mb B6N-private sites, {g}: libraries {len(d)}, all-ALT {int((d.ref == 0).sum())}, ALT {int(d.alt.sum())} / REF {int(d.ref.sum())}")
    say("[4] libraries with REF reads there: " + "; ".join(f"{l}:{int(r.ref)}ref/{int(r.alt)}alt" for (g, l), r in nb[nb.ref > 0].iterrows()))
    # 5. power at Bap1: 129-informative sites in chr14:30-32 Mb
    b129 = 0
    for s in ["129S1_SvImJ", "129P2_OlaHsd", "129S5SvEvBrd"]:
        b129 |= 1 << strains.index(s)
    inf = (S["ci"] == chroms.index("chr14")) & (S["pos0"] >= 30_000_000) & (S["pos0"] < 32_000_000) & keep & ((S["mask"] & np.uint16(b129)) > 0)
    say(f"[5] 129-informative usable sites in chr14:30-32 Mb: {int(inf.sum())}")
    prow = []
    for lib in L.index:
        d = np.load(Path(cdir) / f"{lib}.npz")
        ok = inf[d["idx"]]
        n = d["ref"][ok] + d["alt"][ok]
        w = W[(W.lib == lib) & (W.chrom == "chr14") & (W.mb.isin([30, 31]))]
        prow.append(dict(lib=lib, genotype=L.loc[lib, "genotype"], sites_with_reads=int((n > 0).sum()), reads=int(n.sum()),
                         alt_reads=int(d["alt"][ok].sum()), shared_site_reads_w30_31=float(w.shared_site_reads.sum()),
                         dose_w30_31=",".join(str(x) for x in w.dose.tolist())))
    Pw = pd.DataFrame(prow)
    Pw.to_csv(R / "bap1_power_by_library.tsv", sep="\t", index=False)
    say(f"[5] reads at 129-informative sites chr14:30-32 per library: median {Pw.reads.median():.0f}, min {Pw.reads.min()} ({Pw.loc[Pw.reads.idxmin(),'lib']});"
        f" total alt reads {Pw.alt_reads.sum()} of {Pw.reads.sum()}")
    # 6. Cre per million autosomal reads
    F = pd.read_csv(R / "flox_cre_atac.tsv", sep="\t")
    X = pd.read_csv(R / "sex_idxstats.tsv", sep="\t", comment="#").set_index("lib")
    F["autosomal_reads"] = F.lib.map(X.autosomal_reads)
    F["cre_per_million_autosomal"] = F.cre_reads / F.autosomal_reads * 1e6
    F.to_csv(R / "flox_cre_atac.tsv", sep="\t", index=False, float_format="%.4g")
    say("[6] Cre per M autosomal: " + "; ".join(f"{a}:{b:.2f}" for a, b in zip(F.lib, F.cre_per_million_autosomal)))
    # 7. identity matches across genotype labels
    Pc = pd.read_csv(R / "pairwise_concordance.tsv", sep="\t")
    gm = Pc[Pc.genetic_match]
    cross = gm[[L.loc[a, "genotype"] != L.loc[b, "genotype"] for a, b in zip(gm.lib1, gm.lib2)]]
    say(f"[7] genetic matches: {len(gm)}; across genotype labels: {len(cross)}; across collection dates (same genotype): "
        f"{int((~gm.metadata_compatible).sum())} -> {', '.join(a + '~' + b for a, b in zip(gm[~gm.metadata_compatible].lib1, gm[~gm.metadata_compatible].lib2))}")
    # 8. mutant non-carriers in the core windows and RING1B chr8 dosage strings
    C = pd.read_csv(R / "animal_dosage.tsv.gz", sep="\t").set_index(["chrom", "mb"])
    An = pd.read_csv(R / "animals.tsv", sep="\t").set_index("animal")
    for mb in [49, 50, 57, 61, 64, 68]:
        r = C.loc[("chr8", mb)]
        mut = [a for a in r.index if An.loc[a, "genotype"] == "mut"]
        say(f"[8] chr8:{mb} mutant non-carriers: {[An.loc[a, 'libraries'] for a in mut if r[a] == 0]}; unmeasured mutants {sum(pd.isna(r[a]) for a in mut)}")
    for lib in ["Ring1Bmut1", "Ring1Bmut2", "Ring1Bmut3", "Ring1Bmut4"]:
        d = W[(W.lib == lib) & (W.chrom == "chr8") & (W.mb >= 30) & (W.mb < 72) & W.dose.notna()]
        say(f"[8] {lib} chr8 dose: " + " ".join(f"{m}:{int(x)}" for m, x in zip(d.mb, d.dose)))
    (R / "readme_stats.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main(*sys.argv[1:])
