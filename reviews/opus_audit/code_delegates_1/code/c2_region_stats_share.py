# research/reviews/opus_audit/code_delegates_1/code/c2_region_stats_share.py
"""Audit check C2 (lab_trace/region_stats.py). The 'depth' scale there divides each library's fragment
bin-coverage by its fragment COUNT (n_all or n_unique). Coverage per fragment scales with fragment length,
which differs between libraries, so that scale is not the readable-share scale that the README says it is
("lab = share + offset"). Here the same region sums are divided by each library's readable coverage total
(sum of the 7 readable classes in lab_trace/results/class_sums.tsv), which is the coverage-share scale.
Reports both versions side by side. Read-only on the originals."""
from pathlib import Path
import numpy as np, pandas as pd

LT = Path("/data2/codex/research/investigations/ub_composition/lab_trace/results")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/results")
COUNTS = "/data2/codex/research/investigations/ub_composition/results/counts_H2AK119ubLate.tsv"
READABLE = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
LIBS = [f"Ctrl{i}" for i in range(1, 7)] + [f"Mut{i}" for i in range(1, 7)]
CTRL, MUT = LIBS[:6], LIBS[6:]

c = pd.read_csv(COUNTS, sep="\t", dtype={"date": str})
c["lib"] = c.public_name.str.replace("H2AK119ubLate", "", regex=False)
m = c.set_index("lib")
cs = pd.read_csv(LT / "class_sums.tsv", sep="\t")
rows, per_lib = [], []
for t, nm in [("frag_all", "all"), ("frag_q30u", "q30u")]:
    tot = cs[cs.type == t].set_index("lib")[READABLE].sum(axis=1)
    nfr = m.loc[LIBS, "n_all" if nm == "all" else "n_unique"]
    for l in LIBS:
        per_lib.append(dict(type=t, lib=l, date=m.loc[l, "date"], readable_cov=tot[l], n_frag=nfr[l],
                            cov_per_fragment=tot[l] / nfr[l]))
    for s in ["me3late", "me3ctrl", "pcgenes", "quietwin"]:
        raw = pd.read_csv(LT / f"region_sums_{s}_{t}.tsv.gz", sep="\t").drop_duplicates(["chrom", "start", "end"]).reset_index(drop=True)
        for scale, denom in [("depth_fragcount(original)", nfr), ("readable_cov_share(corrected)", tot[LIBS])]:
            d = raw[LIBS] / (denom[LIBS].to_numpy() / 1e6)
            mc_, mm_ = d[CTRL].mean(1), d[MUT].mean(1)
            ok = (mc_ > 0) & (mm_ > 0)
            lfc = np.log2(mm_[ok] / mc_[ok])
            sums = d.sum()
            per_date = []
            for dt, libs in m.loc[LIBS].groupby("date").groups.items():
                mu = [x for x in libs if x.startswith("Mut")]; ct = [x for x in libs if x.startswith("Ctrl")]
                per_date.append(np.log2(sums[mu]).mean() - np.log2(sums[ct]).mean())
            rows.append(dict(set=s, frag=nm, scale=scale, n_tested=int(ok.sum()), median_lfc=lfc.median(),
                             frac_negative=float((lfc < 0).mean()),
                             ratio_of_sums_6v6=float(np.log2(sums[MUT].mean() / sums[CTRL].mean())),
                             ratio_of_sums_mean_over_dates=float(np.mean(per_date)),
                             per_date=";".join(f"{x:+.3f}" for x in per_date)))
pl = pd.DataFrame(per_lib)
pl.to_csv(OUT / "c2_coverage_per_fragment.tsv", sep="\t", index=False)
r = pd.DataFrame(rows)
r.to_csv(OUT / "c2_region_stats_share.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(pl.round(4).to_string(index=False))
# per-date log2 mut/ctrl of coverage per fragment (the bias the original 'depth' scale carries)
for t in ["frag_all", "frag_q30u"]:
    p = pl[pl.type == t].set_index("lib")
    b = []
    for dt, g in p.groupby("date"):
        mu = g[g.index.str.startswith("Mut")]; ct = g[g.index.str.startswith("Ctrl")]
        b.append(np.log2(mu.cov_per_fragment).mean() - np.log2(ct.cov_per_fragment).mean())
    print(t, "per-date log2 mut/ctrl coverage-per-fragment:", np.round(b, 3), "mean", round(float(np.mean(b)), 3))
print(r.round(3).to_string(index=False))
