# research/reviews/opus_audit/align_filters/verify/code/dup_in_out_peaks.py
# AF-3 verifier: are RING1B duplicates PCR copies (low complexity everywhere) or saturation at strong sites?
# For one chromosome per library: fragments from proper-pair leftmost mates (TLEN>0, primary), keyed by
# (start, TLEN). Duplicate fraction = 1 - unique/total, computed separately for fragments whose midpoint
# lies inside the library's own lab SEACR peaks and outside them. Saturation predicts duplicates
# concentrated in peaks with a low background rate; PCR over-amplification predicts a high rate in both.
# Usage: python dup_in_out_peaks.py SHEET CHROM OUT.tsv
import sys, datetime
import numpy as np, pandas as pd, pysam

def stamp(*a):
    print(datetime.datetime.now(datetime.timezone.utc).strftime("[%Y-%m-%d %H:%M:%S UTC]"), *a, flush=True)

sheet, chrom, out = sys.argv[1], sys.argv[2], sys.argv[3]
ss = pd.read_csv(sheet, encoding="utf-8-sig")
rows = []
for _, r in ss.iterrows():
    pk = pd.read_csv(r["Peaks"], sep="\t", header=None, usecols=[0, 1, 2])
    pk = pk[pk[0] == chrom].sort_values(1)
    starts, ends = pk[1].to_numpy(), pk[2].to_numpy()
    st, tl = [], []
    with pysam.AlignmentFile(r["bamReads"]) as bam:
        for a in bam.fetch(chrom):
            if a.is_secondary or a.is_supplementary or not a.is_proper_pair or a.template_length <= 0:
                continue
            st.append(a.reference_start); tl.append(a.template_length)
    st = np.array(st, dtype=np.int64); tl = np.array(tl, dtype=np.int64)
    mid = st + tl // 2
    i = np.searchsorted(starts, mid, side="right") - 1
    inpk = (i >= 0) & (mid < ends[np.clip(i, 0, None)])
    key = st * 10000 + tl
    res = dict(lib=r["SampleID"], condition=r["Condition"], chrom=chrom, peaks=len(pk), peak_bp=int((ends - starts).sum()))
    for lab, m in (("in", inpk), ("out", ~inpk)):
        k = key[m]
        res[f"n_{lab}"] = len(k)
        res[f"dup_{lab}"] = 1 - len(np.unique(k)) / len(k) if len(k) else np.nan
    res["dup_all"] = 1 - len(np.unique(key)) / len(key)
    res["frip_chrom"] = res["n_in"] / len(key)
    rows.append(res); stamp(res)
d = pd.DataFrame(rows); d.to_csv(out, sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 250); print(d.to_string(index=False)); stamp("done")
