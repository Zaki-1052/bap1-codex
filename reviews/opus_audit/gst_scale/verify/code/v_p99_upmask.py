# research/reviews/opus_audit/gst_scale/verify/code/v_p99_upmask.py
"""Independent check of GS1's mechanism claim: how much of the percentile rule's mutant offset comes from the lab's
UP windows dominating the top percentile.
Re-applies the lab rule to the 16 adult RPKM ('_norm.bw') tracks as one set (chr1-19 + X, 50 bp bins, drop bins
zero in all 16, drop the manual mask, p99 per track) and predicts nf_i = p99_i / p99_ref. Variants: (a) lab rule;
(b) additionally drop bins overlapping the lab UP windows; (c) drop bins overlapping any lab DiffBind window.
Imposed offset per batch = log2(mean_mut(T/nf) / mean_ctrl(T/nf)) - log2(mean_mut(T) / mean_ctrl(T)),
T = whole-autosome RPKM track total (v_bigwig.py). Reference choice cancels.
Second run (after comparing with the auditor): also writes per-track p99 and the geometric-mean definition
-(mean log2 p99_mut - mean log2 p99_ctrl) used by the auditor, and adds variants whose window masks include the
lab's chrX windows (win_*_withX.bed), as the auditor's did.
Output: verify/results/v_p99_upmask.tsv, v_p99_upmask_tracks.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig

OUT = Path(__file__).resolve().parents[1] / "results"
SCR = Path("/data2/codex/work/scratch/opus_audit/gst_scale_verify")
lib = pd.read_csv("/data2/codex/research/reviews/opus_audit/gst_scale/results/lib_table.tsv", sep="\t", dtype={"batch": str})
ad = lib[lib.stage == "adult"].reset_index(drop=True)
MASK = "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"
CH = [f"chr{i}" for i in range(1, 20)] + ["chrX"]
bw0 = pyBigWig.open(ad.norm_bw[0]); clen = {c: bw0.chroms(c) for c in CH}; bw0.close()
nb = {c: (clen[c] - 1) // 50 + 1 for c in CH}
off = np.r_[0, np.cumsum([nb[c] for c in CH])]; OFF = dict(zip(CH, off[:-1])); N = int(off[-1])
X = np.zeros((len(ad), N), dtype=np.float32)
for i, path in enumerate(ad.norm_bw):
    bw = pyBigWig.open(path)
    for c in CH:
        v = np.nan_to_num(bw.values(c, 0, clen[c], numpy=True)[::50], nan=0.0)
        X[i, OFF[c]:OFF[c] + v.size] = v
    bw.close()
    print(ad.track[i], "loaded", flush=True)


def bed_bins(path, half_open=True):
    m = np.zeros(N, bool)
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2])
    for c, s, e in b.itertuples(index=False):
        if c in OFF:
            last = (e - 1) // 50 if half_open else e // 50
            m[OFF[c] + s // 50: min(OFF[c] + last + 1, OFF[c] + nb[c])] = True
    return m


labmask = bed_bins(MASK, half_open=False)      # lab: V2 %/% 50 + 1 .. V3 %/% 50 + 1 (1-based) = 0-based s//50 .. e//50
up = bed_bins(SCR / "win_up.bed"); allw = bed_bins(SCR / "win_all.bed")
upx = bed_bins(SCR / "win_up_withX.bed"); allx = bed_bins(SCR / "win_all_withX.bed")
print("bins: mask", int(labmask.sum()), "UP", int(up.sum()), "all windows", int(allw.sum()), flush=True)
T = pd.concat([pd.read_csv(f, sep="\t", header=None, names=["name", "tot", "nf"]) for f in SCR.glob("bwtot_*__norm.tsv")]).set_index("name").tot
nonzero = (X > 0).any(0)
rows = []
trk = []
for variant, drop in (("lab_rule", labmask), ("minus_UP_windows", labmask | up), ("minus_all_windows", labmask | allw),
                      ("minus_UP_windows_withX", labmask | upx), ("minus_all_windows_withX", labmask | allx)):
    keep = nonzero & ~drop
    p99 = np.array([np.quantile(X[i, keep], 0.99) for i in range(len(ad))])
    nf = p99 / p99[0]
    trk += [dict(variant=variant, track=t, p99=float(v)) for t, v in zip(ad.track, p99)]
    for batch, s in ad.groupby("batch"):
        tt = np.array([T[f"{t}__norm"] for t in s.track]); nn = nf[s.index]
        g = s.genotype.to_numpy()
        base = np.log2(tt[g == "mut"].mean() / tt[g == "ctrl"].mean())
        scaled = np.log2((tt / nn)[g == "mut"].mean() / (tt / nn)[g == "ctrl"].mean())
        lp = np.log2(p99[s.index])
        rows.append(dict(variant=variant, batch=batch, kept_bins=int(keep.sum()), imposed_offset_log2=scaled - base,
                         imposed_offset_geometric=-(lp[g == "mut"].mean() - lp[g == "ctrl"].mean())))
    print(variant, "done", flush=True)
R = pd.DataFrame(rows); R.to_csv(OUT / "v_p99_upmask.tsv", sep="\t", index=False)
pd.DataFrame(trk).to_csv(OUT / "v_p99_upmask_tracks.tsv", sep="\t", index=False)
print(R.pivot(index="variant", columns="batch", values="imposed_offset_geometric").round(4).to_string())
print(R.pivot(index="variant", columns="batch", values="imposed_offset_log2").round(4).to_string())
