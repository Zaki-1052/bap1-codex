# research/reviews/opus_audit/astra_unreviewed/code/four_dna_L2.py
"""L2 spot check: recompute 4,001 bp window T/M/H pool means from integer evoC counts
for all landmarks on chr18 and chr19 and compare with four_dna.parquet (scope window).
Definition (four_dna/methods.md): plus C of each CpG observed in all 16 pools; T = num_modC,
M = num_mC, H = num_hmC over num_modC + num_C, percent; average dyads within the interval.
Window: summit-2000 .. summit+2000 inclusive (zero-based, half-open [c-2000, c+2001)).
"""
import numpy as np, pandas as pd
R = "/data2/codex/research/investigations"; W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
keys = pd.read_csv(f"{R}/polycomb/results/methyl_keys_main.tsv", sep="\t")
four = pd.read_parquet(f"{R}/inside_genes/results/four_dna.parquet")
win = four[four.scope == "window"].set_index("landmark")
LIB = pd.read_csv(f"{R}/acquisition/results/libraries.tsv", sep="\t")
rows = []
for chrom in ["chr18", "chr19"]:
    pos = np.load(f"{W}/cg/{chrom}.npz")["pos"]
    a = np.load(f"{W}/quant/adult/{chrom}.npz"); p = np.load(f"{W}/quant/P12/{chrom}.npz")
    # assemble 16 libraries in offset order
    raw = {}
    for z in (a, p):
        for i, s in enumerate(z["sample_id"]):
            raw[s] = z["raw"][:, i, :]
    order = list(LIB.sort_values("offset").sample_id)
    arr = np.stack([raw[s] for s in order], axis=1)  # n x 16 x 5
    den = arr[:, :, 2] + arr[:, :, 3]
    common = (den > 0).all(axis=1)
    for shift_label, shift in [("pos_as_is", 0), ("pos_minus1", -1)]:
        P = pos + shift
        k = keys[keys.chrom == chrom]
        for r in k.itertuples():
            lo, hi = r.center - 2000, r.center + 2001
            idx = np.where((P >= lo) & (P < hi) & common)[0]
            if len(idx) == 0:
                continue
            d = den[idx].astype(float)
            T = (100 * arr[idx, :, 2] / d).mean(0); M = (100 * arr[idx, :, 0] / d).mean(0); H = (100 * arr[idx, :, 1] / d).mean(0)
            ref = win.loc[r.landmark]
            rows.append(dict(landmark=r.landmark, chrom=chrom, shift=shift_label, n_mine=len(idx), n_ref=ref.n,
                             maxdiffT=np.max(np.abs(T - ref[[f"T{i}" for i in range(16)]].values.astype(float))),
                             maxdiffM=np.max(np.abs(M - ref[[f"M{i}" for i in range(16)]].values.astype(float))),
                             maxdiffH=np.max(np.abs(H - ref[[f"H{i}" for i in range(16)]].values.astype(float)))))
res = pd.DataFrame(rows)
res.to_csv(f"{OUT}/four_dna_L2.tsv", sep="\t", index=False)
print(res.groupby("shift")[["maxdiffT", "maxdiffM", "maxdiffH"]].describe().T.round(6))
print(res.groupby("shift").apply(lambda g: pd.Series(dict(landmarks=len(g), n_equal=(g.n_mine == g.n_ref).mean(), within_1e6=((g[["maxdiffT","maxdiffM","maxdiffH"]].max(axis=1)) < 1e-6).mean()))))
