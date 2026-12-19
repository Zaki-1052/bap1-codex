# research/reviews/opus_audit/rederive_me3_compartment/gate_classes.py
"""Gate: class-level shares and effects, to compare with published values before stratifying.
Date units = geometric mean of library shares within genotype and date; pair units = numbered pairs."""
import time
import numpy as np, pandas as pd
from common import libraries, load_counts, CLS, HERE

OUT = f"{HERE}/results"


def main():
    import os
    os.makedirs(OUT, exist_ok=True)
    libs = libraries()
    rows = []
    for _, r in libs.iterrows():
        d = load_counts(r.lib)
        d = d[d.cls > 0]
        tot = d.n.sum()
        s = d.groupby("cls").n.sum()
        for c, name in CLS.items():
            rows.append(dict(lib=r.lib, assay=r.assay, genotype=r.genotype, unit=r.unit, pair=r.pair,
                             cls=name, n=int(s.get(c, 0)), readable_total=int(tot), share=s.get(c, 0) / tot))
    sh = pd.DataFrame(rows)
    sh.to_csv(f"{OUT}/class_shares_by_library.tsv", sep="\t", index=False)
    # unit effects
    sh["l2"] = np.log2(sh.share)
    g = sh.groupby(["assay", "unit", "cls", "genotype"]).l2.mean().unstack("genotype")
    eff = (g["mut"] - g["ctrl"]).rename("log2_mut_ctrl").reset_index()
    eff.to_csv(f"{OUT}/class_effects_by_date_or_unit.tsv", sep="\t", index=False)
    pr = sh.groupby(["assay", "pair", "cls", "genotype"]).l2.mean().unstack("genotype")
    effp = (pr["mut"] - pr["ctrl"]).rename("log2_mut_ctrl").reset_index()
    effp.to_csv(f"{OUT}/class_effects_by_numbered_pair.tsv", sep="\t", index=False)
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    print("adult H2AK119ub, date units (published means: active +0.330, me3_only -0.165, quiet_inter -0.126, quiet_genic -0.210)")
    t = eff[eff.assay == "ub_adult"].pivot(index="cls", columns="unit", values="log2_mut_ctrl")
    t["mean"] = t.mean(1); print(t.round(4).to_string())
    print("adult H3K27me3, numbered pairs (published me3_only -0.253/-0.294/-0.086/-0.316; quiet +0.040/+0.162/-0.077/+0.094)")
    t = effp[effp.assay == "me3_adult"].pivot(index="cls", columns="pair", values="log2_mut_ctrl")
    t["mean"] = t.mean(1); print(t.round(4).to_string())
    # quiet = genic + inter combined
    q = sh[sh.cls.isin(["quiet_genic", "quiet_inter"])].groupby(["lib", "assay", "genotype", "unit", "pair"]).share.sum().reset_index()
    q["l2"] = np.log2(q.share)
    for a, unit in [("me3_adult", "pair"), ("ub_adult", "unit"), ("ring1b_adult", "unit"), ("me3_p12", "unit"), ("me1_adult", "unit")]:
        x = q[q.assay == a].groupby([unit, "genotype"]).l2.mean().unstack()
        print(a, "quiet (genic+inter) by", unit, (x["mut"] - x["ctrl"]).round(4).to_dict())
    for a in ("ring1b_adult", "me3_p12", "me1_adult"):
        t = eff[eff.assay == a].pivot(index="cls", columns="unit", values="log2_mut_ctrl")
        t["mean"] = t.mean(1); print(a); print(t.round(4).to_string())


if __name__ == "__main__":
    main()
