# research/reviews/opus_audit/gst_young/code/enrich.py
"""Signal-to-background at the adult-changed sites in each age, and a library-level interaction test.

1. Enrichment of each site set per library = (fragments in set / bp of set) / (autosomal q15 fragments / autosomal bp).
   A young-library enrichment near 1 would mean the adult-up sites carry no GST signal at that age, so a
   genotype change of the specific signal would be diluted by background in the observed log ratio.
2. Background-corrected bound: with enrichment E in controls and background assumed equal in both genotypes at
   genome-average density, an observed log2 ratio r corresponds to a specific-signal ratio
   (E * 2^r - 1) / (E - 1). Applied to the point estimate and to the replicate 95% upper bound of P13 and P12.
3. Library-level interaction: (adult effect) - (young effect) on the aggregate lab_up / lab_down log2 shares,
   Welch-Satterthwaite interval over the four groups, for a250917 vs P13 (5 v 5 each) and for the mean of
   (a250917, a250724) vs the mean of (P13, P12).
Outputs: results/enrichment.tsv, results/background_bound.tsv, results/interaction_aggregate.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_young")
FAI = "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai"
AUT = [f"chr{i}" for i in range(1, 20)]

lib = pd.read_csv(RES / "library_table.tsv", sep="\t", dtype={"batch": str})
lib["grp"] = np.where(lib.stage == "adult", "a" + lib.batch, lib.stage)
reg = pd.read_csv(RES / "regions_adult.tsv.gz", sep="\t")
C = pd.read_parquet(SCR / "counts_adult_q15.parquet")
assert (C.rid.values == reg.rid.values).all()
fai = pd.read_csv(FAI, sep="\t", header=None, index_col=0)
aut_bp = int(fai.loc[AUT, 1].sum())
SETS = {"lab_up": (reg.FDR < 0.05) & (reg.Fold > 0), "lab_down": (reg.FDR < 0.05) & (reg.Fold < 0), "lab_ns": reg.FDR > 0.5}

rows = []
share = {}
for k, m in SETS.items():
    bp = int((reg.b - reg.a)[m].sum())
    s = C.loc[m.values, lib.track].sum(axis=0)
    share[k] = np.log2(s / lib.set_index("track").aut_frag_q15)
    enr = (s / bp) / (lib.set_index("track").aut_frag_q15 / aut_bp)
    for t, e in enr.items():
        r = lib.set_index("track").loc[t]
        rows.append(dict(site_set=k, n_sites=int(m.sum()), bp=bp, track=t, grp=r.grp, genotype=r.genotype, enrichment=float(e)))
E = pd.DataFrame(rows)
E.to_csv(RES / "enrichment.tsv", sep="\t", index=False)
summ = E.groupby(["site_set", "grp", "genotype"]).enrichment.agg(["mean", "min", "max", "count"]).reset_index()
pd.set_option("display.width", 200)
print(summ.to_string())

# background-corrected bounds from effects_aggregate.tsv (lib scale)
A = pd.read_csv(RES / "effects_aggregate.tsv", sep="\t")
brows = []
for k in ("lab_up", "lab_down"):
    for grp, run in (("a250917", "a250917"), ("a250724", "a250724"), ("a260404", "a260404"), ("P13", "P13"), ("P12", "P12")):
        Ec = summ[(summ.site_set == k) & (summ.grp == grp) & (summ.genotype == "ctrl")]["mean"].iloc[0]
        a = A[(A.site_set == k) & (A.scale == "lib") & (A.run == run)].iloc[0]
        for lab, r in (("point", a.effect), ("rep_lo", a.get("rep_lo")), ("rep_hi", a.get("rep_hi"))):
            if pd.isna(r):
                continue
            num = Ec * 2 ** r - 1
            spec = np.log2(num / (Ec - 1)) if num > 0 else -np.inf
            brows.append(dict(site_set=k, run=run, ctrl_enrichment=Ec, which=lab, observed_log2=r, specific_log2=spec))
B = pd.DataFrame(brows)
B.to_csv(RES / "background_bound.tsv", sep="\t", index=False)
print(B.to_string())

# library-level interaction on aggregate shares
irows = []
for k in ("lab_up", "lab_down"):
    v = share[k]
    def grp_vals(g, gt):
        return v[lib[(lib.grp == g) & (lib.genotype == gt)].track].values
    def contrast(weights):
        # weights: {grp: w}; effect = sum w * (mean mut - mean ctrl)
        est, var, dfn, dfd = 0.0, 0.0, 0.0, 0.0
        terms = []
        for g, w in weights.items():
            for gt, sgn in (("mut", 1), ("ctrl", -1)):
                x = grp_vals(g, gt)
                est += w * sgn * x.mean()
                vi = w ** 2 * x.var(ddof=1) / len(x)
                terms.append((vi, len(x) - 1))
        var = sum(t[0] for t in terms)
        df = var ** 2 / sum(t[0] ** 2 / t[1] for t in terms)
        h = stats.t.ppf(0.975, df) * np.sqrt(var)
        return est, est - h, est + h, df
    for name, w in (("a250917_minus_P13", {"a250917": 1, "P13": -1}),
                    ("adult2runs_minus_young2runs", {"a250917": .5, "a250724": .5, "P13": -.5, "P12": -.5}),
                    ("P13_only", {"P13": 1}), ("a250917_only", {"a250917": 1})):
        est, lo, hi, df = contrast(w)
        irows.append(dict(site_set=k, scale="lib", contrast=name, estimate=est, lo=lo, hi=hi, df=df))
I = pd.DataFrame(irows)
I.to_csv(RES / "interaction_aggregate.tsv", sep="\t", index=False)
print(I.to_string())
