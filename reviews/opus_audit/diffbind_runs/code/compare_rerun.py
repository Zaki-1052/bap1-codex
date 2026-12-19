# research/reviews/opus_audit/diffbind_runs/code/compare_rerun.py
# Compare the replayed P12 H2AK119ub DiffBind results with the archived lab tables.
# Join on region coordinates; report row agreement, call agreement and the largest
# absolute differences in Conc, Fold, p and FDR.
import sys, datetime as dt
import numpy as np, pandas as pd
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
H = ["seqnames","start","end","width","strand","Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR"]
def rd(p):
    f = open(p).readline().split("\t")[0]
    return pd.read_csv(p, sep="\t") if f == "seqnames" else pd.read_csv(p, sep="\t", header=None, names=H)
for spec in sys.argv[1:]:
    mine, lab = spec.split("=")
    A, B = rd(mine), rd(lab)
    m = A.merge(B, on=["seqnames","start","end"], suffixes=("_rerun","_lab"))
    log(f"{mine.split('/')[-1]} ({len(A)} rows) vs {lab.split('/')[-1]} ({len(B)} rows): joined {len(m)}")
    for c in ["Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR"]:
        d = (m[c+"_rerun"] - m[c+"_lab"]).abs()
        log(f"   {c}: max|diff|={d.max():.3g}")
    sa, sb = m.FDR_rerun < 0.05, m.FDR_lab < 0.05
    log(f"   FDR<0.05 rerun {int((A.FDR<0.05).sum())} lab {int((B.FDR<0.05).sum())}; joined both {int((sa&sb).sum())}, rerun only {int((sa&~sb).sum())}, lab only {int((~sa&sb).sum())}; sign agreement {float((np.sign(m.Fold_rerun)==np.sign(m.Fold_lab)).mean()):.6f}")
