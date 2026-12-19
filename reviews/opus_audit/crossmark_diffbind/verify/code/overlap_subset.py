# research/reviews/opus_audit/crossmark_diffbind/verify/code/overlap_subset.py
# Does H3K27ac signal inside H3K27me3 peaks come from peaks overlapping H3K27ac peaks (bivalent)?
# Split the 4H rows into those overlapping any control H3K27ac BED row (+-1 kb) and the rest; per-date
# log2(mut share / ctrl share) of H3K27ac fragments in each subset (q15, per-peak overlap counts).
import sys, datetime, numpy as np, pandas as pd
SCR, OUT = sys.argv[1], sys.argv[2]
print("start", datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
ac = pd.read_csv("/data2/rs_256/workdir/DPA/consensus_peaksets/220310index25H3K27acLatePeakRegions_subtracted.bed", sep="\t", header=None, usecols=[0,1,2], names=["c","s","e"])
pk = pd.read_csv(f"{SCR}/peakcounts_4H_q15.tsv.gz", sep="\t")
ov = np.zeros(len(pk), bool)
for c, g in pk.groupby("seqnames"):
    a = ac[ac.c==c].sort_values("s"); s = a.s.values - 1000; e = a.e.values + 1000
    emax = np.maximum.accumulate(e)
    i = np.searchsorted(s, g.end.values, "left")  # ac rows with s < peak end
    hit = (i > 0) & (emax[np.maximum(i-1,0)] > g.start.values - 1)
    ov[g.index.values] = hit
print("4H rows overlapping an H3K27ac peak (+-1 kb):", ov.sum(), "of", len(pk))
cls = pd.read_csv(f"{SCR}/class_counts.tsv", sep="\t"); cls = cls[(cls.mapq=="q15")&(cls.mark=="H3K27ac")]
rows=[]
for name, sel in [("overlap_ac", ov), ("no_overlap_ac", ~ov), ("all", np.ones(len(pk),bool))]:
    per=[]; sh = {s: pk.loc[sel, s].sum()/cls.set_index("sample").total[s] for s in cls["sample"]}
    for d, h in cls.groupby("date"):
        m = np.mean([sh[s] for s in h[h.genotype=="mut"]["sample"]]); c = np.mean([sh[s] for s in h[h.genotype=="ctrl"]["sample"]])
        per.append(np.log2(m/c))
    nc = pk.loc[sel, cls["sample"]]
    lr = np.log2((nc[cls[cls.genotype=="mut"]["sample"]].div(cls[cls.genotype=="mut"].total.values/1e7).mean(1)+0.5)/
                 (nc[cls[cls.genotype=="ctrl"]["sample"]].div(cls[cls.genotype=="ctrl"].total.values/1e7).mean(1)+0.5))
    rows.append(dict(subset=name, n=int(sel.sum()), share_log2_mean_of_dates=round(np.mean(per),3), per_date=";".join(f"{x:+.3f}" for x in per),
                     depth_median_peak_log2=round(float(lr.median()),3), lab_up=int(((pk.FDR<=0.05)&(pk.Fold>0)&sel).sum()), lab_down=int(((pk.FDR<=0.05)&(pk.Fold<0)&sel).sum())))
r = pd.DataFrame(rows); print(r.to_string(index=False)); r.to_csv(f"{OUT}/overlap_subset_verify.tsv", sep="\t", index=False)
print("end", datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
