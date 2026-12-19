# research/reviews/opus_audit/diffbind_runs/code/pca_p12_marks.py
# PCA of P12 libraries on all consensus regions versus only the FDR<0.05 regions
# (what dba.plotPCA(dbAnalyze, contrast=1) draws), from the per-library
# normalized counts the lab saved for the three P12 full-peak runs.
# DiffBind's PCA uses log2 normalized counts; here log2(x+1), centred, no scaling.
# Collection run: libraries 1-2 of each genotype were collected 2023-08-15 and
# 3-4 on 2024-12-06 (sample sheets; sibling genotype sweep dates).
import sys, datetime as dt
import numpy as np, pandas as pd
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
E = "/data2/rs_256/workdir/DPA/early"
runs = {"H2AK119ub": "250823_Bap1_early_K119ub", "H3K27ac": "261031_P12_K27ac_fullpeak", "H3K27me3": "261031_P12_K27me3_fullpeak"}
batch = {"ctrl1": "2023", "ctrl2": "2023", "mut1": "2023", "mut2": "2023", "ctrl3": "2024", "ctrl4": "2024", "mut3": "2024", "mut4": "2024"}
rows = []
for mark, run in runs.items():
    nc = pd.read_csv(f"{E}/{run}/{run}_normalized_counts.csv", index_col=0)
    res = pd.read_csv(f"{E}/{run}/{run}_diffbind_results.txt", sep="\t")
    S = [c for c in nc.columns if c.startswith(("ctrl", "mut"))]
    key = lambda d: list(zip(d.seqnames, d.start, d.end))
    sig = set(k for k, f in zip(key(res), res.FDR) if f < 0.05)
    for label, mask in (("all consensus regions", np.ones(len(nc), bool)),
                        ("FDR<0.05 regions only", np.array([k in sig for k in key(nc)]))):
        X = np.log2(nc.loc[mask, S].to_numpy(float) + 1)
        Xc = X - X.mean(1, keepdims=True)                 # centre each region across libraries
        U, s, Vt = np.linalg.svd(Xc - Xc.mean(0), full_matrices=False) if False else np.linalg.svd(Xc.T - Xc.T.mean(0), full_matrices=False)
        ve = 100 * s**2 / (s**2).sum()
        pcs = U * s
        g = np.array([0 if x.startswith("ctrl") else 1 for x in S]); b = np.array([0 if batch[x] == "2023" else 1 for x in S])
        def sep(v, lab):   # |difference of group means| / pooled sd on one PC
            a, c = v[lab == 0], v[lab == 1]
            return abs(a.mean() - c.mean()) / np.sqrt((a.var(ddof=1) + c.var(ddof=1)) / 2)
        r = dict(mark=mark, run=run, sites=label, n_regions=int(mask.sum()), PC1_pct=round(ve[0], 1), PC2_pct=round(ve[1], 1),
                 PC1_genotype_sep=round(sep(pcs[:, 0], g), 2), PC1_collection_sep=round(sep(pcs[:, 0], b), 2),
                 PC2_genotype_sep=round(sep(pcs[:, 1], g), 2), PC2_collection_sep=round(sep(pcs[:, 1], b), 2),
                 PC1_scores=";".join(f"{x}:{v:.1f}" for x, v in zip(S, pcs[:, 0])), PC2_scores=";".join(f"{x}:{v:.1f}" for x, v in zip(S, pcs[:, 1])))
        rows.append(r); log(str(r))
pd.DataFrame(rows).to_csv(sys.argv[1], sep="\t", index=False)
