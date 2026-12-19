# research/reviews/opus_audit/crossmark_diffbind/verify/code/recount.py
# Verifier's independent recount (does not reuse the auditor's counts or bins).
# For each adult H3K27ac (10) and H3K27me3 (8) library listed in the lab sample sheets:
#  * per-peak overlap counts (>=1 bp, fragment outer span vs BED [start,end)) for the rows of the
#    lab tables K27ac_inK27me3 (4H) and K27me3_inK27ac (4C);
#  * class counts by fragment midpoint on a 100 bp grid:
#      ac_peak / me3_peak  (midpoint inside any BED row of the set),
#      flank_me3 / flank_ac (5-20 kb outside each peak of that set, excluding +-5 kb around any peak
#                            of either set and the DiffBind default blacklist),
#      remote   (>=50 kb from any peak of either set, not blacklisted),
#      total.
# Two MAPQ variants: q0 (all fragments in the parquet) and q15 (min mate MAPQ >= 15).
import sys, json, datetime
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
DPA = Path("/data2/rs_256/workdir/DPA")
BED = {"ac": DPA/"consensus_peaksets/220310index25H3K27acLatePeakRegions_subtracted.bed",
       "me3": DPA/"consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed"}
LAB = {"4H": DPA/"in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
       "4C": DPA/"in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt"}
BLACK = Path("/data2/codex/research/reviews/opus_audit/crossmark_diffbind/results/mm10_blacklist_greylistchip.bed")  # DiffBind/GreyListChIP mm10 blacklist export (data file only)
META = Path("/data2/codex/research/investigations/fragments/results/public_metadata.tsv")
AUTOS = [f"chr{i}" for i in range(1, 20)]
LEN = dict(zip(AUTOS, [195471971,182113224,160039680,156508116,151834684,149736546,145441459,129401921,
                       124595110,130694993,122082543,120129022,120421639,124902244,104043685,98207768,
                       94987271,90702639,61431566]))
G = 100
print("start", now(), flush=True)
beds = {k: pd.read_csv(p, sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"]) for k,p in BED.items()}
beds = {k: v[v.chrom.isin(AUTOS)].reset_index(drop=True) for k,v in beds.items()}
bl = pd.read_csv(BLACK, sep="\t", header=None, usecols=[0,1,2], names=["chrom","start","end"])
print({k: len(v) for k,v in beds.items()}, "blacklist", len(bl), flush=True)

def paint(arr, s, e):
    s = np.clip(s // G, 0, len(arr)); e = np.clip(-(-e // G), 0, len(arr))
    d = np.zeros(len(arr)+1, np.int32); np.add.at(d, s, 1); np.add.at(d, e, -1)
    arr |= np.cumsum(d[:-1]) > 0

masks = {}
for c in AUTOS:
    n = LEN[c] // G + 1
    m = {k: np.zeros(n, bool) for k in ["ac_peak","me3_peak","excl","flank_me3","flank_ac","near50","black"]}
    for k in ("ac","me3"):
        b = beds[k][beds[k].chrom == c]; s, e = b.start.values, b.end.values
        paint(m[f"{k}_peak"], s, e); paint(m["excl"], s-5000, e+5000); paint(m["near50"], s-50000, e+50000)
        paint(m[f"flank_{k}"], s-20000, s-5000); paint(m[f"flank_{k}"], e+5000, e+20000)
    bb = bl[bl.chrom == c]; paint(m["black"], bb.start.values, bb.end.values)
    m["flank_me3"] &= ~(m["excl"] | m["black"]); m["flank_ac"] &= ~(m["excl"] | m["black"])
    m["remote"] = ~(m["near50"] | m["black"])
    masks[c] = m
terr = {k: int(sum(masks[c][k].sum() for c in AUTOS))*G for k in ["ac_peak","me3_peak","flank_me3","flank_ac","remote"]}
print("territory bp", terr, flush=True)

labrows = {}
for k,p in LAB.items():
    t = pd.read_csv(p, sep="\t"); t = t[t.seqnames.isin(AUTOS)].reset_index(drop=True)
    labrows[k] = t[["seqnames","start","end","Conc_mut","Conc_ctrl","Fold","FDR"]]

meta = pd.read_csv(META, sep="\t")
libs = meta[meta.public_name.str.match(r"H3K27(ac|me3)Late")][["run_accession","public_name","collection_date","sex","birth_date"]].copy()
libs["mark"] = np.where(libs.public_name.str.contains("me3"), "H3K27me3", "H3K27ac")
libs["genotype"] = np.where(libs.public_name.str.contains("Mut"), "mut", "ctrl")
def path(r):
    if r.mark == "H3K27ac": return f"/data2/codex/work/retained/fragments/{r.run_accession}.parquet"
    return f"/data2/codex/work/retained/polycomb/fragments/{r.run_accession}.parquet"
libs["path"] = libs.apply(path, axis=1)
assert len(libs) == 18, len(libs)

classrows = []; peakcounts = {("4H","q0"): {}, ("4H","q15"): {}, ("4C","q0"): {}, ("4C","q15"): {}}
for _, r in libs.sort_values(["mark","public_name"]).iterrows():
    t = pq.read_table(r.path, columns=["ch","left","span","mapq"]).to_pandas()
    for q in ("q0","q15"):
        tt = t if q == "q0" else t[t.mapq >= 15]
        rec = dict(sample=r.public_name, run=r.run_accession, mark=r.mark, genotype=r.genotype,
                   date=r.collection_date, sex=r.sex, mapq=q, total=len(tt))
        for k in ["ac_peak","me3_peak","flank_me3","flank_ac","remote"]: rec[k] = 0
        pk = {"4H": np.zeros(len(labrows["4H"]), np.int64), "4C": np.zeros(len(labrows["4C"]), np.int64)}
        for ci, c in enumerate(AUTOS, start=1):
            x = tt[tt.ch == ci]; a = x.left.values.astype(np.int64); b = a + x.span.values.astype(np.int64)
            mid = ((a + b) // 2) // G
            for k in ["ac_peak","me3_peak","flank_me3","flank_ac","remote"]:
                rec[k] += int(masks[c][k][mid].sum())
            sa = np.sort(a); sb = np.sort(b)
            for key in ("4H","4C"):
                lr = labrows[key]; sel = (lr.seqnames == c).values
                s = lr.start.values[sel] - 1; e = lr.end.values[sel]   # DiffBind 1-based closed -> 0-based half-open
                pk[key][sel] = np.searchsorted(sa, e, "left") - np.searchsorted(sb, s, "right")
        classrows.append(rec)
        for key in ("4H","4C"): peakcounts[(key,q)][r.public_name] = pk[key]
    print(now(), r.public_name, r.mark, "frags", len(t), flush=True)
cls = pd.DataFrame(classrows); cls.to_csv(OUT/"class_counts.tsv", sep="\t", index=False)
libs.drop(columns=["path"]).to_csv(OUT/"libraries.tsv", sep="\t", index=False)
for (key,q), d in peakcounts.items():
    df = pd.concat([labrows[key].reset_index(drop=True), pd.DataFrame(d)], axis=1)
    df.to_csv(OUT/f"peakcounts_{key}_{q}.tsv.gz", sep="\t", index=False)
json.dump(terr, open(OUT/"territory_bp.json","w"))
print("end", now(), flush=True)
