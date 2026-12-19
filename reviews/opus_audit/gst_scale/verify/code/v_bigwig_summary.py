# research/reviews/opus_audit/gst_scale/verify/code/v_bigwig_summary.py
"""Summaries of v_bigwig.py outputs (GS1):
  1. per-batch log2 mutant/control of whole-autosome track totals, percentile (rnorm) vs RPKM (norm);
     difference = offset imposed by the percentile rule relative to RPKM;
  2. per-track nf = norm / rnorm (median ratio over chr1 intervals with rnorm >= 1);
  3. provenance of pooled MeCP2Ctrl/Mut.bw at the gene level: pooled gene-body means vs the mean of the 8 adult
     rnorm tracks (with 260404) and of the 7 (without 260404); slope through origin, max relative difference;
  4. gene-body median log2(pooled mut / pooled ctrl) and fraction negative (section 65e premise).
Output: verify/results/v_bigwig_offsets.tsv, v_bigwig_nf.tsv, v_pooled_provenance.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"]
T = pd.concat([pd.read_csv(f, sep="\t", header=None, names=["name", "aut_total", "nf"]) for f in SCR.glob("bwtot_*.tsv")])
T = T.set_index("name")
G = {f.stem[3:]: np.load(f) for f in SCR.glob("bw_*.npy")}
need = [f"{t}__{k}" for t in ad.track for k in ("norm", "rnorm")] + ["pooled_ctrl", "pooled_mut"]
missing = [n for n in need if n not in T.index or n not in G]
assert not missing, missing

rows = []
for batch, s in list(ad.groupby("batch")) + [("7v7_diffbind14", ad[ad.batch != "260404"]), ("8v8_all", ad)]:
    r = dict(batch=batch)
    for k in ("norm", "rnorm"):
        c = T.loc[[f"{t}__{k}" for t in s[s.genotype == "ctrl"].track], "aut_total"].mean()
        m = T.loc[[f"{t}__{k}" for t in s[s.genotype == "mut"].track], "aut_total"].mean()
        r[f"log2_mut_ctrl_{k}"] = np.log2(m / c)
    r["percentile_minus_rpkm"] = r["log2_mut_ctrl_rnorm"] - r["log2_mut_ctrl_norm"]
    rows.append(r)
rows.append(dict(batch="pooled_tracks", log2_mut_ctrl_rnorm=np.log2(T.loc["pooled_mut", "aut_total"] / T.loc["pooled_ctrl", "aut_total"])))
O = pd.DataFrame(rows); O.to_csv(OUT / "v_bigwig_offsets.tsv", sep="\t", index=False)
print(O.round(4).to_string())

nf = pd.DataFrame([dict(track=t, batch=b, genotype=g, nf_norm_over_rnorm=T.loc[f"{t}__rnorm", "nf"],
                        total_ratio_norm_over_rnorm=T.loc[f"{t}__norm", "aut_total"] / T.loc[f"{t}__rnorm", "aut_total"])
                   for t, b, g in zip(ad.track, ad.batch, ad.genotype)])
nf.to_csv(OUT / "v_bigwig_nf.tsv", sep="\t", index=False)
print(nf.round(4).to_string())

prov = []
for geno, pooled in (("ctrl", "pooled_ctrl"), ("mut", "pooled_mut")):
    y = G[pooled]
    for label, s in (("mean_rnorm_8_with_260404", ad), ("mean_rnorm_7_without_260404", ad[ad.batch != "260404"]),
                     ("mean_norm_8_with_260404", ad)):
        k = "norm" if "norm_8" in label and "rnorm" not in label else "rnorm"
        x = np.mean([G[f"{t}__{k}"] for t in s[s.genotype == geno].track], axis=0)
        ok = (x > 0) & (y > 0)
        slope = float((x[ok] * y[ok]).sum() / (x[ok] ** 2).sum())
        prov.append(dict(pooled=pooled, candidate=label, n_genes=int(ok.sum()), slope=slope,
                         max_rel_diff=float(np.max(np.abs(y[ok] - x[ok]) / y[ok])),
                         median_rel_diff=float(np.median(np.abs(y[ok] - x[ok]) / y[ok]))))
P = pd.DataFrame(prov); P.to_csv(OUT / "v_pooled_provenance.tsv", sep="\t", index=False)
print(P.to_string())
with np.errstate(divide="ignore", invalid="ignore"):
    r = np.log2(G["pooled_mut"] / G["pooled_ctrl"])
r = r[np.isfinite(r)]
print("pooled gene-body median log2 mut/ctrl %.4f, frac negative %.4f, n %d" % (np.median(r), (r < 0).mean(), r.size))
