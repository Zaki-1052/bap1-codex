# research/reviews/opus_audit/rederive_offsets_background/verify/code/v_track_totals.py
"""Verifier recomputation of plotted-track totals over readable autosomal 50 bp bins (key number (a))
and test of finding F2 (float32 accumulation in p99_other_marks.py).
Independent route ('exact'): for every bigWig interval [s,e) with value v, add
  v * 50 * (number of readable 50 bp bins spanned by the interval)
using a cumulative count of readable bins (labels_50bp.npz code < 7), accumulated with math.fsum.
Emulation route ('emu32' / 'emu64'): a copy of the binning and row-sum of p99_other_marks.py, summed
in float32 (as Opus did) and in float64, to see whether float32 reproduces Opus's readable_total.
Also counts intervals not on the 50 bp grid.
Usage: python v_track_totals.py MARK OUT.tsv"""
import sys, time, math
import numpy as np, pandas as pd, pyBigWig
BIN = 50
mark, out = sys.argv[1], sys.argv[2]
CH = [f"chr{i}" for i in range(1, 20)]
z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
if mark == "H3K27me3":
    tracks = [f"H3K27me3{g}{i}.bw" for g in ("ctrl", "mut") for i in range(1, 5)]
else:
    n = 6 if mark == "H2AK119ub" else 5
    tracks = [f"{mark}{g}{i}.bw" for g in ("Ctrl", "Mut") for i in range(1, n + 1)]
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), mark, flush=True)
bws = [pyBigWig.open(f"/data/rs_256/genomewide_plots/{f}") for f in tracks]

def opus_binned(iv, n, dtype):  # copy of p99_other_marks.binned with selectable dtype
    out_ = np.zeros(n, dtype=dtype)
    if iv is None:
        return out_
    a = np.array(iv, dtype=np.float64); s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
    nb = (e - s + BIN - 1) // BIN
    idx = np.repeat(s // BIN, nb) + (np.arange(nb.sum()) - np.repeat(np.cumsum(nb) - nb, nb))
    out_[np.minimum(idx, n - 1)] = np.repeat(v, nb)
    return out_

exact = {t: [] for t in tracks}
emu32 = np.zeros(len(tracks)); emu64 = np.zeros(len(tracks))
offgrid = np.zeros(len(tracks), np.int64); nint = np.zeros(len(tracks), np.int64)
for c in CH:
    lab = z[f"lab_{c}"]
    readable = (lab < 7).astype(np.int64)
    C = np.r_[0, np.cumsum(readable)]
    L = bws[0].chroms(c)
    n = L // BIN + 1
    rows32, rows64 = [], []
    for k, (t, bw) in enumerate(zip(tracks, bws)):
        assert bw.chroms(c) == L
        iv = bw.intervals(c)
        a = np.array(iv, dtype=np.float64)
        s, e, v = a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2]
        nint[k] += s.size
        offgrid[k] += int(((s % BIN) != 0).sum() + (((e % BIN) != 0) & (e != L)).sum())
        b0 = np.minimum(s // BIN, lab.size); b1 = np.minimum((e + BIN - 1) // BIN, lab.size)
        nread = C[b1] - C[b0]
        exact[t].append(math.fsum((v * nread * BIN).tolist()))
        rows32.append(opus_binned(iv, n, np.float32))
    M = np.vstack(rows32)
    rd = lab[:n] < 7 if lab.size >= n else np.r_[lab < 7, np.zeros(n - lab.size, bool)]
    sub = M[:, :rd.size][:, rd]
    emu32 += sub.sum(axis=1) * BIN
    emu64 += sub.astype(np.float64).sum(axis=1) * BIN
    print(c, "done", time.strftime("%H:%M:%S", time.gmtime()), "sub C-contig", sub.flags["C_CONTIGUOUS"], "F-contig", sub.flags["F_CONTIGUOUS"], flush=True)
    del M, sub
D = pd.DataFrame({"mark": mark, "track": tracks, "exact_readable_total": [math.fsum(exact[t]) for t in tracks],
                  "emu32_total": emu32, "emu64_total": emu64, "n_intervals": nint, "n_offgrid_ends": offgrid})
O = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/p99_other_marks.tsv", sep="\t")
D = D.merge(O[["track", "readable_total"]].rename(columns={"readable_total": "opus_readable_total"}), on="track", how="left")
D["opus_over_exact"] = D.opus_readable_total / D.exact_readable_total
D["emu32_over_opus"] = D.emu32_total / D.opus_readable_total
D["emu64_over_exact"] = D.emu64_total / D.exact_readable_total
D.to_csv(out, sep="\t", index=False)
pd.set_option("display.width", 250)
print(D.to_string(index=False))
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
