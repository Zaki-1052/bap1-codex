# research/reviews/opus_audit/diffbind_runs/code/same_consensus_pairs.py
# Pairs of P12 401 bp runs with identical row counts: are they the same counts
# with different condition labels (label change), or different counts?
# Joins on window coordinates; compares overall Conc (label-free mean of
# normalized log2 counts) and group Conc columns.
import sys, datetime as dt
import pandas as pd, numpy as np
H = ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]
def rd(p):
    first = open(p).readline().split("\t")[0]
    d = pd.read_csv(p, sep="\t") if first == "seqnames" else pd.read_csv(p, sep="\t", header=None, names=H)
    d.columns = H if first != "seqnames" else ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]
    return d
D = "/data2/rs_256/workdir/DPA/early"
pairs = [("H3K27me3_early_BAP1/H3K27me3_early_BAP1_diffbind_results.txt", "K27me3_P12_08052025_CT/K27me3_P12_08052025_CT_diffbind_results.txt"),
         ("H2AK119ub_early_BAP1/H2AK119ub_early_BAP1_diffbind_results.txt", "K119ub_P12_08052025/K119ub_P12_08052025_diffbind_results.txt"),
         ("K119ub_P12_08052025/K119ub_P12_08052025_diffbind_results.txt", "261008_P12K119ub_originaldb/261008_P12K119ub_originaldb_diffbind_results.txt"),
         ("H3K27ac_early_BAP1/H3K27ac_early_BAP1_diffbind_results.txt", "K27ac_P12_08052025/K27ac_P12_08052025_diffbind_results.txt")]
for a, b in pairs:
    A, B = rd(f"{D}/{a}"), rd(f"{D}/{b}")
    m = A.merge(B, on=["seqnames","start","end"], suffixes=("_a","_b"))
    print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {a.split('/')[0]} ({len(A)} rows) vs {b.split('/')[0]} ({len(B)} rows): shared windows {len(m)}")
    for c in ["Conc","Conc_g1","Conc_g2","Fold"]:
        diff = (m[c+"_a"] - m[c+"_b"]).abs()
        print(f"   {c}: max|diff|={diff.max():.3g} median|diff|={diff.median():.3g} r={np.corrcoef(m[c+'_a'], m[c+'_b'])[0,1]:.4f}")
    print(f"   FDR<0.05: {int((A.FDR<0.05).sum())} vs {int((B.FDR<0.05).sum())}; min FDR {A.FDR.min():.3g} vs {B.FDR.min():.3g}")
