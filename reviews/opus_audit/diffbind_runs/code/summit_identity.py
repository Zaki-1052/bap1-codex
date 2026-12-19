# research/reviews/opus_audit/diffbind_runs/code/summit_identity.py
# Which 401 bp DiffBind run shares its summit windows with each full-peak run?
# DiffBind places a summit at the position of maximum pooled read pileup of the
# samples in the run. Two runs on the same consensus regions and the same samples
# give identical summit windows; a different sample set moves many summits.
# The full-peak "_ap" tables record, for each full peak, the 401 bp summit window
# from dba.count(summits=200) on the same DBA object (ap_ml_* scripts).
import datetime as dt, sys
import pandas as pd

def log(m):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {m}", flush=True)

inv = pd.read_csv(sys.argv[1], sep="\t")
P = dict(zip(inv.label, inv.path))
HEADLESS = ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]

def read(label):
    p = P[label]
    first = open(p).readline().split("\t")[0]
    if first in ("seqnames", "Summit_Chr", "Peak_Chr"):
        return pd.read_csv(p, sep="\t")
    return pd.read_csv(p, sep="\t", header=None, names=HEADLESS)

def keyset(df, c, s, e):
    d = df.dropna(subset=[s])
    return set(zip(d[c].astype(str), d[s].astype(int), d[e].astype(int)))

pairs = {
 "adult_ub_fullpeak_ap": ["adult_ub_original_401", "adult_ub_v2_401", "adult_ub_v3_401", "adult_ub_earlylate_401"],
 "adult_ac_fullpeak_ap": ["adult_ac_401"],
 "adult_me3_fullpeak_ap": ["adult_me3_401"],
 "p12_ub_250823_ap": ["p12_ub_early_2025-05", "p12_ub_08052025", "p12_ub_261008_originaldb"],
}
# the P12 K27ac/K27me3 261031 full-peak runs also wrote _ap tables
P["p12_ac_261031_fullpeak_ap"] = P["p12_ac_261031_fullpeak"].replace("_results.txt", "_results_ap.txt")
P["p12_me3_261031_fullpeak_ap"] = P["p12_me3_261031_fullpeak"].replace("_results.txt", "_results_ap.txt")
pairs["p12_ac_261031_fullpeak_ap"] = ["p12_ac_early_2025-05", "p12_ac_08052025"]
pairs["p12_me3_261031_fullpeak_ap"] = ["p12_me3_early_2025-05", "p12_me3_08052025_CT"]

out = []
for full, cands in pairs.items():
    f = read(full)
    fs = keyset(f, "Summit_Chr", "Summit_Start", "Summit_End")
    # summit windows can be shared by several full peaks; count distinct windows
    for c in cands:
        s = read(c)
        ss = keyset(s, "seqnames", "start", "end")
        inter = len(fs & ss)
        # near matches: same chromosome, start within 25 bp
        sdf = pd.DataFrame(list(ss), columns=["c","s","e"]).sort_values(["c","s"])
        near = 0
        for chrom, g in pd.DataFrame(list(fs - ss), columns=["c","s","e"]).groupby("c"):
            h = sdf[sdf.c == chrom].s.values
            if len(h) == 0: continue
            import numpy as np
            idx = np.searchsorted(h, g.s.values)
            lo = np.abs(g.s.values - h[np.clip(idx-1, 0, len(h)-1)])
            hi = np.abs(g.s.values - h[np.clip(idx, 0, len(h)-1)])
            near += int((np.minimum(lo, hi) <= 25).sum())
        r = dict(full_run=full, window_run=c, full_distinct_summits=len(fs), window_rows=len(ss),
                 exact_shared=inter, frac_of_full=round(inter/len(fs),4), frac_of_window=round(inter/len(ss),4),
                 within_25bp_not_exact=near)
        out.append(r); log(str(r))
pd.DataFrame(out).to_csv(sys.argv[2], sep="\t", index=False)
log(f"wrote {sys.argv[2]}")
