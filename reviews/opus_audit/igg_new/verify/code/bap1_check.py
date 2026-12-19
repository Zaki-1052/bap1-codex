# research/reviews/opus_audit/igg_new/verify/code/bap1_check.py
"""Verifier (igg_new/verify): Bap1 floxed core vs flanks in the IgG bigWigs, with own event counting,
own binomial tests, and calibration on (a) adult plotted bigWigs of known genotype and (b) P12 fragment
files (MAPQ>=30, unique, midpoint) of known genotype from independent animals.
Core chr14:31,254,033-31,256,791; flanks 31,243,400-31,253,400 and 31,257,400-31,267,400 (task definition).
Density = signal (or fragments) per non-N bp of the lab hard-masked mm10.
"""
import numpy as np, pandas as pd, pyBigWig, pysam, pyarrow.parquet as pq
from scipy.stats import binom, beta
CHR = "chr14"; CORE = (31254033, 31256791); FL = [(31243400, 31253400), (31257400, 31267400)]
fa = pysam.FastaFile("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
def nonN(a, b):
    s = fa.fetch(CHR, a, b); return sum(1 for x in s if x not in "Nn")
Lc = nonN(*CORE); Lf = sum(nonN(a, b) for a, b in FL)
print("non-N bp core", Lc, "of", CORE[1] - CORE[0], "; flanks", Lf, "of", sum(b - a for a, b in FL))
def bw_sum(bw, a, b):
    v = bw.values(CHR, a, b, numpy=True); return float(np.nansum(v))
def runs(bw, a, b):
    """contiguous nonzero runs in [a,b): (start,end,max,integral)"""
    iv = bw.intervals(CHR, a, b) or []
    out = []; cur = None
    for s, e, v in iv:
        s = max(s, a); e = min(e, b)
        if v <= 0: continue
        if cur and s == cur[1]:
            cur = [cur[0], e, max(cur[2], v), cur[3] + v * (e - s)]
        else:
            if cur: out.append(cur)
            cur = [s, e, v, v * (e - s)]
    if cur: out.append(cur)
    return out
rows = []
def ratio_row(name, group, core, flank, unit):
    r = (core / Lc) / (flank / Lf) if flank > 0 else np.nan
    rows.append({"track": name, "group": group, "core": core, "flank": flank, "unit": unit, "ratio": r})
prof = []
for name, path in [("IgG1", "/data2/codex/repos/new/igv/IgGnegCtrl1.bw"), ("IgG2", "/data2/codex/repos/new/igv/IgGnegCtrl2.bw")]:
    bw = pyBigWig.open(path)
    c = bw_sum(bw, *CORE); f = sum(bw_sum(bw, a, b) for a, b in FL)
    ratio_row(name, "IgG", c, f, "value*bp")
    rc = runs(bw, *CORE); rf = [x for a, b in FL for x in runs(bw, a, b)]
    # event counts: (i) runs, (ii) sum of run maxima (min reads to explain each run), (iii) integral/150
    for lab_, rr in [("core", rc), ("flank", rf)]:
        print(name, lab_, "runs", len(rr), "sum_max", sum(x[2] for x in rr), "integral/150", round(sum(x[3] for x in rr) / 150, 1),
              "integral/300", round(sum(x[3] for x in rr) / 300, 1))
    print(name, "core runs:", [(int(s), int(e), v) for s, e, v, _ in rc])
    for lab_, kc, kf in [("runs", len(rc), len(rf)), ("sum_max", sum(x[2] for x in rc), sum(x[2] for x in rf)),
                         ("int300", round(sum(x[3] for x in rc) / 300), round(sum(x[3] for x in rf) / 300))]:
        kc, kf = int(kc), int(kf); n = kc + kf
        R = (kc / Lc) / (kf / Lf)
        # exact CI for p = kc/n mapped to ratio
        lo = beta.ppf(0.025, kc, n - kc + 1) if kc > 0 else 0.0; hi = beta.ppf(0.975, kc + 1, n - kc)
        tor = lambda p: (p / (1 - p)) * (Lf / Lc)
        for R0 in [0.35, 0.5]:
            p0 = R0 * Lc / (R0 * Lc + Lf); P = binom.sf(kc - 1, n, p0)
            print(f"  {name} {lab_}: core {kc} flank {kf} ratio {R:.2f} CI [{tor(lo):.2f},{tor(hi):.2f}]  P(core>=obs | R={R0}) = {P:.2e}")
    # 500 bp profile across the region
    for a in range(31243000, 31268000, 500):
        prof.append({"track": name, "start": a, "sum": bw_sum(bw, a, a + 500)})
pd.DataFrame(prof).to_csv("results/bap1_profile_500bp.tsv", sep="\t", index=False)
# adult plotted bigWigs of known genotype (lab percentile-normalized tracks; ratio is scale-free)
G = "/data/rs_256/genomewide_plots/"
for mark in ["ATAC", "H2AK119ub"]:
    for g, lab_ in [("ctrl" if mark == "ATAC" else "Ctrl", "ctrl"), ("mut" if mark == "ATAC" else "Mut", "mut")]:
        for i in range(1, 7):
            bw = pyBigWig.open(f"{G}{mark}{g}{i}.bw")
            ratio_row(f"{mark}{g}{i}", f"adult_{mark}_{lab_}", bw_sum(bw, *CORE), sum(bw_sum(bw, a, b) for a, b in FL), "bigwig")
# P12 fragment files (independent animals, MAPQ>=30, unique, midpoint)
F = "/data2/codex/work/retained/opus/fragments/"
for mark in ["H2AK119ub", "H3K27ac", "H3K27me3"]:
    for g in ["Ctrl", "Mut"]:
        for i in range(1, 5):
            t = pq.read_table(f"{F}{mark}Early{g}{i}.parquet").to_pandas()
            if i == 1 and g == "Ctrl" and mark == "H2AK119ub": print("P12 parquet columns:", list(t.columns), t.dtypes.to_dict())
            chcol = t["ch"]
            sel = (chcol.astype(str).isin(["14", "chr14"]))
            t = t[sel & (t.mapq >= 30)].drop_duplicates(["left", "span"])
            mid = t.left.to_numpy(np.int64) + t.span.to_numpy(np.int64) // 2
            kc = int(((mid >= CORE[0]) & (mid < CORE[1])).sum()); kf = int(sum(((mid >= a) & (mid < b)).sum() for a, b in FL))
            ratio_row(f"{mark}Early{g}{i}", f"P12_{mark}_{g.lower()}", kc, kf, "fragments")
D = pd.DataFrame(rows); D.to_csv("results/bap1_ratios_verify.tsv", sep="\t", index=False)
print(D.round(3).to_string(index=False))
print(D.groupby("group").ratio.agg(["median", "min", "max", "count"]).round(3).to_string())
