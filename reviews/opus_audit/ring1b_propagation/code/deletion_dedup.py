# research/reviews/opus_audit/ring1b_propagation/code/deletion_dedup.py
"""Robustness of the premise: is the Bap1 floxed-core deficit in RING1B mutant libraries 1-4 still
called when (a) duplicate fragments are collapsed and each fragment is counted once (not both mates),
and (b) between-library overdispersion among controls is allowed for?

Input: Astra's polycomb fragment parquets (all proper pairs from the lab BAMs, duplicates retained;
columns ch, left (0-based), span, mapq = min mate MAPQ, fwd_r1), one per RING1B library.
Windows exactly as in settle_ctrl3/bap1_floxed_coverage.py: core chr14:31,254,033-31,256,791 (1-based),
flanks 31,243,400-31,253,400 and 31,257,400-31,267,400 (0-based half-open); midpoint rule.
Also counts a wider flank (+-50 kb beyond the same inner edges) as a sensitivity.

Overdispersion: estimate a beta-binomial (quasi) dispersion from the 4 control libraries' core/(core+flank)
proportions (moment estimator); report each mutant's odds relative to the pooled control odds with a
dispersion-inflated interval, and the same for each control (leave-one-out).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import beta as B, norm

FR = Path("/data2/codex/work/retained/polycomb/bam_fragments")
OUT = Path(__file__).resolve().parents[1] / "results"
LIBS = ["Ring1Bctrl1", "Ring1Bmut1", "Ring1Bctrl2", "Ring1Bmut2", "Ring1Bctrl3", "Ring1Bmut3", "Ring1Bctrl4", "Ring1Bmut4"]
CORE = (31254033 - 1, 31256791)
FL = [(31253400 - 10000, 31253400), (31257400, 31257400 + 10000)]
FLW = [(31253400 - 50000, 31253400), (31257400, 31257400 + 50000)]


def count(lib):
    t = pq.read_table(FR / f"{lib}.parquet", filters=[("ch", "=", 14)], columns=["left", "span", "mapq"]).to_pandas()
    t = t[(t.left > 31_150_000) & (t.left < 31_350_000)]
    t["mid"] = t.left.astype(np.int64) + t.span.astype(np.int64) // 2
    res = {"library": lib}
    for dedup in [False, True]:
        x = t[t.mapq >= 30]
        if dedup:
            x = x.drop_duplicates(["left", "span"])
        tag = "dedup" if dedup else "all"
        res[f"core_{tag}"] = int(((x.mid >= CORE[0]) & (x.mid < CORE[1])).sum())
        res[f"flank_{tag}"] = int(sum(((x.mid >= a) & (x.mid < b)).sum() for a, b in FL))
        res[f"flankwide_{tag}"] = int(sum(((x.mid >= a) & (x.mid < b)).sum() for a, b in FLW))
    return res


def overdispersed(df, core, flank):
    """Moment estimate of beta-binomial intra-class correlation rho among controls, then
    per-library log odds ratio vs pooled other controls with variance inflated by (1+(n-1)rho)."""
    c = df[df.library.str.contains("ctrl")]
    n = (c[core] + c[flank]).to_numpy(float)
    k = c[core].to_numpy(float)
    p = k.sum() / n.sum()
    # Pearson chi-square / df estimates phi = 1 + (nbar-1) rho
    chi = (((k - n * p) ** 2) / (n * p * (1 - p))).sum()
    phi = max(chi / (len(n) - 1), 1.0)
    rows = []
    for r in df.itertuples():
        ref = c[c.library != r.library]
        k0, f0 = ref[core].sum(), ref[flank].sum()
        k1, f1 = getattr(r, core), getattr(r, flank)
        lor = np.log((k1 + .5) / (f1 + .5)) - np.log((k0 + .5) / (f0 + .5))
        se = np.sqrt(1 / (k1 + .5) + 1 / (f1 + .5) + 1 / (k0 + .5) + 1 / (f0 + .5))
        rows.append({"library": r.library, "core": k1, "flank": f1, "retention": np.exp(lor),
                     "lo_binom": np.exp(lor - 1.96 * se), "hi_binom": np.exp(lor + 1.96 * se),
                     "lo_overdisp": np.exp(lor - 1.96 * se * np.sqrt(phi)), "hi_overdisp": np.exp(lor + 1.96 * se * np.sqrt(phi)),
                     "phi_controls": phi})
    return pd.DataFrame(rows)


def main():
    df = pd.DataFrame([count(l) for l in LIBS])
    df.to_csv(OUT / "deletion_counts_dedup.tsv", sep="\t", index=False)
    print(df.to_string(index=False))
    pd.set_option("display.width", 220)
    out = []
    for tag in ["all", "dedup"]:
        for fl in ["flank", "flankwide"]:
            r = overdispersed(df, f"core_{tag}", f"{fl}_{tag}")
            r.insert(0, "flank_def", fl)
            r.insert(0, "fragments", tag)
            out.append(r)
    O = pd.concat(out)
    O.to_csv(OUT / "deletion_retention_overdispersed.tsv", sep="\t", index=False, float_format="%.4g")
    print(O.round(3).to_string(index=False))
    # within-pair odds ratios (dedup, 10 kb flanks)
    pairs = [("p1", "Ring1Bctrl1", "Ring1Bmut1"), ("p2", "Ring1Bctrl2", "Ring1Bmut2"),
             ("p3", "Ring1Bctrl3", "Ring1Bmut3"), ("p4", "Ring1Bctrl4", "Ring1Bmut4")]
    d = df.set_index("library")
    for tag in ["all", "dedup"]:
        for p, c, m in pairs:
            kc, fc, km, fm = d.loc[c, f"core_{tag}"], d.loc[c, f"flank_{tag}"], d.loc[m, f"core_{tag}"], d.loc[m, f"flank_{tag}"]
            lor = np.log((km + .5) / (fm + .5)) - np.log((kc + .5) / (fc + .5))
            se = np.sqrt(1 / (km + .5) + 1 / (fm + .5) + 1 / (kc + .5) + 1 / (fc + .5))
            print(f"{tag} {p}: mut {km}/{fm} ctrl {kc}/{fc} OR {np.exp(lor):.2f} [{np.exp(lor-1.96*se):.2f},{np.exp(lor+1.96*se):.2f}]")


if __name__ == "__main__":
    main()
