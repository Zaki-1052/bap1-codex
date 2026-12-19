# research/reviews/opus_audit/igg_new/code/atoh1_vs_active.py
"""Is the IgG pileup at the Atoh1 3' region (chr6:64,733,500-64,735,000) explained by ordinary IgG background at an
accessible, active enhancer? Compare it with IgG signal at every P12 H3K27ac full peak (up, down and invariant;
young tissue, where the Atoh1 enhancer is active): signal per bp in a 1.5 kb window at the peak centre over the
signal per bp in +-1 Mb around it. Peaks touching the lab blacklist are dropped. DiffBind full-peak BEDs use
one-based inclusive starts (research/memory/fullpeaks.md); a 1 bp offset is irrelevant at this scale."""
import sys, datetime
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bwsum import IGG, CHROMS, cumulative
FP = "/data2/codex/repos/early-modality/data/fullpeak/P12_H3K27ac_fullpeak_{}.bed"
BL = "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed"
OUT = Path(__file__).resolve().parents[1] / "results"
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
P = pd.concat([pd.read_csv(FP.format(k), sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"]).assign(cls=k)
               for k in ("up", "down", "invariant")])
P = P[P.chrom.isin(CHROMS)].copy()
bl = pd.read_csv(BL, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
def touches(df):
    out = np.zeros(len(df), bool)
    for c, d in bl.groupby("chrom"):
        m = (df.chrom == c).to_numpy()
        if not m.any(): continue
        s, e = df.start.to_numpy()[m], df.end.to_numpy()[m]
        hit = np.zeros(m.sum(), bool)
        for a, b in zip(d.s, d.e):
            hit |= (s < b) & (e > a)
        out[m] = hit
    return out
P = P[~touches(P)]
P["mid"] = (P.start + P.end) // 2
atoh1 = pd.DataFrame({"chrom": ["chr6"], "start": [64733500], "end": [64735000], "cls": ["Atoh1_3prime"], "mid": [64734250]})
A = pd.concat([P, atoh1], ignore_index=True)
rows = []
for name, path in IGG.items():
    bw = pyBigWig.open(path)
    v = np.full(len(A), np.nan)
    for c in CHROMS:
        m = (A.chrom == c).to_numpy()
        if not m.any(): continue
        x, y = cumulative(bw, c)
        mid = A.mid.to_numpy()[m].astype(float)
        core = np.interp(mid + 750, x, y) - np.interp(mid - 750, x, y)
        fl = (np.interp(mid + 1_000_000, x, y) - np.interp(mid - 1_000_000, x, y)) - core
        flbp = (np.minimum(mid + 1_000_000, bw.chroms()[c]) - np.maximum(mid - 1_000_000, 0)) - 1500
        v[m] = (core / 1500) / (fl / flbp)
    A[name] = v
    pk = A[A.cls != "Atoh1_3prime"][name]
    at = A[A.cls == "Atoh1_3prime"][name].iloc[0]
    rows.append(dict(track=name, n_peaks=len(pk), median=pk.median(), q99=pk.quantile(0.99), q999=pk.quantile(0.999),
                     maximum=pk.max(), atoh1_window=at, n_peaks_ge_atoh1=int((pk >= at).sum())))
R = pd.DataFrame(rows)
R.to_csv(OUT / "atoh1_vs_active.tsv", sep="\t", index=False)
print(R.round(2).to_string(index=False))
top = A.sort_values("IgGnegCtrl1", ascending=False).head(12)
print("\ntop P12 H3K27ac windows by IgGnegCtrl1 enrichment:\n", top.round(2).to_string(index=False))
