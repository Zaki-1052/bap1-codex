# research/reviews/opus_audit/rederive_offsets_background/code/identity_me3.py
"""Second identity test for the plotted H3K27me3 and H3K27ac tracks (chr19, 1 kb).
(1) full correlation matrix of log1p(mean-scaled) profiles;
(2) genotype-centred fingerprint: subtract each genotype's mean profile from the tracks
    and from the fragment libraries separately, then correlate the residuals.
Residual correlation identifies library-specific fluctuations (sampling and
preparation), which are shared only between a track and its own reads."""
import glob, sys, time
import numpy as np, pandas as pd
S = sys.argv[1]
tk, fk = {}, {}
for f in glob.glob(f"{S}/track_chr19_1kb_*.npz"):
    z = np.load(f); tk.update({k: z[k] for k in z.files})
for f in glob.glob(f"{S}/frag_chr19_1kb_*.npz"):
    z = np.load(f); fk.update({k: z[k] for k in z.files})
print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
pd.set_option("display.width", 250)
for mark, pre in (("me3", "H3K27me3Late"), ("ac", "H3K27acLate")):
    tracks = sorted(k for k in tk if k.startswith(mark + "_")); libs = sorted(k for k in fk if k.startswith(pre))
    n = min(min(tk[t].size for t in tracks), min(fk[l].size for l in libs))
    tr = lambda x: np.log1p(x[:n].astype(float) / x[:n].mean())
    T = np.array([tr(tk[t]) for t in tracks]); F = np.array([tr(fk[l]) for l in libs])
    ok = (T.sum(0) > 0) & (F.sum(0) > 0)
    T, F = T[:, ok], F[:, ok]
    C = np.corrcoef(np.vstack([T, F]))[: len(tracks), len(tracks):]
    print(f"\n{mark}: raw correlation (rows plotted tracks, columns public libraries), {ok.sum()} chr19 kb bins")
    print(pd.DataFrame(C, index=tracks, columns=libs).round(3).to_string())
    tg = np.array(["ctrl" in t for t in tracks]); fg = np.array(["Ctrl" in l for l in libs])
    Tr = T.copy(); Fr = F.copy()
    for g in (True, False):
        Tr[tg == g] -= T[tg == g].mean(0); Fr[fg == g] -= F[fg == g].mean(0)
    R = np.corrcoef(np.vstack([Tr, Fr]))[: len(tracks), len(tracks):]
    print(f"{mark}: genotype-centred residual correlation")
    print(pd.DataFrame(R, index=tracks, columns=libs).round(3).to_string())
    best = R.argmax(1)
    print("residual best match:", {t: libs[b] for t, b in zip(tracks, best)})
