# verify/code/v1_pcheck.py
# Recompute FitHiC2 as-run p-values for the lab's significant adult anchor pairs as an
# uncorrected binomial test: bdtrc(count-1, observedInterAllSum, interChrProb), constants from FitHiC.fithic.log.
import re, sys, numpy as np, pandas as pd
from scipy.special import bdtrc
T2 = "/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/trans_v2"
LOG = {"adult": "/data2/rs_256/hic/cool/exploratory/polycomb_loops_development/fithic_trans/{c}_100_out/FitHiC.fithic.log",
       "P13": "/data2/rs_256/hic/cool/exploratory/polycomb_loops_development/fithic_trans_P13/{c}_100_out/FitHiC.fithic.log"}
for tp in ["adult", "P13"]:
    for c in ["ctrl", "mut"]:
        txt = open(LOG[tp].format(c=c)).read()
        nsum = int(re.search(r"Observed, Inter-chr all: pairs= (\d+)\s+totalCount= (\d+)", txt).group(2))
        npairs = int(re.search(r"Observed, Inter-chr all: pairs= (\d+)", txt).group(1))
        pi = float(re.search(r"Interchromosomal probability is ([0-9.e-]+)", txt).group(1))
        d = pd.read_csv(f"{T2}/{tp}/{c}_100_sig_anchor_trans.csv")
        p = bdtrc(d.contactCount.values - 1, nsum, pi)
        pv = d["p-value"].values; z = pv == 0
        rel = np.abs(p[~z] - pv[~z]) / pv[~z]
        print(f"  {tp} {c}: rows with file p==0: {z.sum()}, recomputed p<1e-300 among them: {(p[z] < 1e-300).sum()}")
        print(f"{tp} {c}: rows {len(d)} inter pairs {npairs} sum {nsum} pi {pi:.6e} (1/pairs {1/npairs:.6e}); "
              f"bias1,bias2 unique {sorted(set(d.bias1))},{sorted(set(d.bias2))}; max rel dev p {rel.max():.2e}; "
              f"min count {d.contactCount.min()} max q {d['q-value'].max():.3e}")
