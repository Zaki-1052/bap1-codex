# research/reviews/opus_audit/igg_new/verify/code/followup_checks.py
"""Verifier follow-ups (igg_new/verify), after the advisor review:
(1) raw bigWig intervals in the Bap1 core (replaces the inline snippet in logs/bap1_core_intervals.log);
(2) IgG2 core count with the single stack 31,254,100-31,254,550 removed, binomial vs R=0.35 and 0.5;
(3) exact CI for the IgG1/IgG2 ratio-of-ratios (conditional binomial on core counts given flank-normalised
    totals) under each event-count definition;
(4) pooled P12 mutant/control core:flank fragment counts;
(5) share of each IgG track's readable autosomal signal inside the lab blacklist (250123blacklist.bed).
"""
import numpy as np, pandas as pd, pyBigWig
from scipy.stats import binom, beta
Lc, Lf = 2704, 15433
CHR = "chr14"; CORE = (31254033, 31256791)
for n, p in [("IgG1", "/data2/codex/repos/new/igv/IgGnegCtrl1.bw"), ("IgG2", "/data2/codex/repos/new/igv/IgGnegCtrl2.bw")]:
    bw = pyBigWig.open(p)
    print(n, "core intervals:", [(s, e, v) for s, e, v in bw.intervals(CHR, *CORE) if v > 0])
# (2) IgG2 stack removed: value*bp inside 31,254,100-31,254,550 subtracted from the core
bw2 = pyBigWig.open("/data2/codex/repos/new/igv/IgGnegCtrl2.bw")
core = float(np.nansum(bw2.values(CHR, *CORE, numpy=True))); stack = float(np.nansum(bw2.values(CHR, 31254100, 31254550, numpy=True)))
def test(kc, kf, Lcore):
    n = kc + kf; R = (kc / Lcore) / (kf / Lf)
    lo = beta.ppf(0.025, kc, n - kc + 1) if kc > 0 else 0.0; hi = beta.ppf(0.975, kc + 1, n - kc)
    tor = lambda q: (q / (1 - q)) * (Lf / Lcore)
    out = {"kc": kc, "kf": kf, "ratio": R, "lo": tor(lo), "hi": tor(hi)}
    for R0 in [0.35, 0.5]:
        p0 = R0 * Lcore / (R0 * Lcore + Lf); out[f"P_R{R0}"] = binom.sf(kc - 1, n, p0)
    return out
Lc_nostack = Lc - 450   # stack span is fully non-N inside the core (checked: core has 54 N bp, none in the stack, see below)
import pysam
fa = pysam.FastaFile("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
nN_stack = sum(1 for x in fa.fetch(CHR, 31254100, 31254550) if x in "Nn"); print("N bp in stack span:", nN_stack)
Lc_nostack = Lc - (450 - nN_stack)
rows = []
# flank counts per definition from bap1_check.log: value/300 -> 34; sum_max -> 56; runs -> 24
r = test(int(round((core - stack) / 300)), 34, Lc_nostack); r.update(def_="value/300, stack removed"); rows.append(r)
# runs and sum_max without the stack run (stack run had max 9, it is one run)
r = test(5 - 1, 24, Lc_nostack); r.update(def_="runs, stack run removed"); rows.append(r)
r = test(22 - 9, 56, Lc_nostack); r.update(def_="sum_max, stack run removed"); rows.append(r)
print("IgG2 core value*bp", core, "stack", stack)
print(pd.DataFrame(rows).round(4).to_string(index=False))
# (3) ratio-of-ratios IgG1/IgG2: conditional on kc1+kc2 = K, kc1 ~ Bin(K, w1*rho/(w1*rho + w2)), w = kf (flank-normalised exposure)
def ror(kc1, kf1, kc2, kf2):
    K = kc1 + kc2
    lo = beta.ppf(0.025, kc1, K - kc1 + 1) if kc1 > 0 else 0.0; hi = beta.ppf(0.975, kc1 + 1, K - kc1)
    to = lambda q: (q / (1 - q)) * (kf2 / kf1)   # rho = (kc1/kf1)/(kc2/kf2)
    return (kc1 / kf1) / (kc2 / kf2), to(lo), to(hi)
for lab, a in [("value/300", (9, 34, 15, 34)), ("sum_max", (16, 51, 22, 56)), ("runs", (7, 21, 5, 24))]:
    est, lo, hi = ror(*a)
    print(f"IgG1/IgG2 ratio-of-ratios ({lab}): {est:.2f} [{lo:.2f}, {hi:.2f}] (approximate: flank counts treated as fixed exposure)")
# (4) pooled P12 counts
D = pd.read_csv("results/bap1_ratios_verify.tsv", sep="\t")
for g in ["P12_H2AK119ub", "P12_H3K27ac", "P12_H3K27me3", "adult_ATAC", "adult_H2AK119ub"]:
    c = D[D.group == f"{g}_ctrl"]; m = D[D.group == f"{g}_mut"]
    if g.startswith("P12"):
        rc = (c.core.sum() / Lc) / (c.flank.sum() / Lf); rm = (m.core.sum() / Lc) / (m.flank.sum() / Lf)
        print(f"{g}: pooled ctrl {int(c.core.sum())}/{int(c.flank.sum())} ratio {rc:.3f}; pooled mut {int(m.core.sum())}/{int(m.flank.sum())} ratio {rm:.3f}; mut/ctrl {rm/rc:.3f}")
        # exact CI of mut/ctrl ratio-of-ratios via conditional binomial on core counts with flank exposures
        est, lo, hi = ror(int(m.core.sum()), int(m.flank.sum()), int(c.core.sum()), int(c.flank.sum()))
        print(f"   mut/ctrl ratio-of-ratios {est:.3f} [{lo:.3f}, {hi:.3f}] (approximate)")
    else:
        print(f"{g}: median ctrl {c.ratio.median():.3f}, median mut {m.ratio.median():.3f}, mut/ctrl {m.ratio.median()/c.ratio.median():.3f}")
# (5) blacklist share of IgG signal
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"); cc = np.load("/data2/codex/work/scratch/opus_audit/igg_new_verify/igg_bins50.npz")
bl = pd.read_csv("/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
for g in ["igg1", "igg2"]:
    tot = 0.0; inbl = 0.0; inbl_qi = 0.0
    for ch in CH:
        l = z[f"lab_{ch}"]; x = cc[f"{g}_{ch}"].astype(float); m = np.zeros(l.size, bool)
        for r in bl[bl.chrom == ch].itertuples(): m[r.start // BIN:(r.end - 1) // BIN + 1] = True
        rd = l < 7; tot += x[rd].sum(); inbl += x[rd & m].sum(); inbl_qi += x[rd & m & (l == 0)].sum()
    print(f"{g}: share of readable autosomal signal in lab blacklist {inbl/tot:.4f} (of which quiet_inter {inbl_qi/tot:.4f})")
