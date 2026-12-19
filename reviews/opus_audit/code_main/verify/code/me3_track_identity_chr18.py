# research/reviews/opus_audit/code_main/verify/code/me3_track_identity_chr18.py
"""Independent check of CM-F2 (verifier of unit code_main).

Question: are plotted adult H3K27me3{ctrl,mut}{1,2}.bw swapped relative to the public library numbering?
Method (differs from the auditor's chr19 / 50 bp midpoint test): chromosome 18, full-span fragment pileup
(all fragments, MAPQ>=30, deduplicated on (ch,left,span)) averaged in 200 bp bins, compared with the
bigwig mean signal in the same bins. Pearson r on log1p values and on raw values, plus r of
genotype-centred residuals (track minus mean of same-genotype tracks vs library minus mean of
same-genotype libraries), which removes the shared biological profile and keeps library-specific noise.
Usage: python me3_track_identity_chr18.py OUT_PREFIX
"""
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyBigWig

CHROM, CODE, BIN = "chr18", 18, 200
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
FR = "/data2/codex/work/retained/opus/fragments_me3_adult/{}.parquet"
BW = "/data/rs_256/genomewide_plots/H3K27me3{}{}.bw"


def log(*a):
    print(datetime.now(timezone.utc).strftime("%H:%M:%S"), *a, flush=True)


def frag_profile(path, length):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[(t.ch == CODE) & (t.mapq >= 30)].drop_duplicates(["ch", "left", "span"])
    d = np.zeros(length + 1, dtype=np.int32)
    s = t.left.to_numpy(np.int64)
    e = np.minimum(s + t.span.to_numpy(np.int64), length)
    np.add.at(d, s, 1)
    np.add.at(d, e, -1)
    cov = np.cumsum(d[:-1])
    nb = length // BIN
    return cov[: nb * BIN].reshape(nb, BIN).mean(axis=1), len(t)


def bw_profile(path, length):
    b = pyBigWig.open(path)
    nb = length // BIN
    v = np.array(b.stats(CHROM, 0, nb * BIN, type="mean", nBins=nb), dtype=float)
    b.close()
    return np.nan_to_num(v)


def main(prefix):
    log("start")
    m = pd.read_csv(META, sep="\t", dtype=str)
    m = m[m.public_name.str.startswith("H3K27me3Late")].set_index("public_name")
    b0 = pyBigWig.open(BW.format("ctrl", 1))
    length = b0.chroms()[CHROM]
    b0.close()
    libs, nfr = {}, {}
    for name, r in m.iterrows():
        libs[name], nfr[name] = frag_profile(FR.format(r.run_accession), length)
        log(name, r.run_accession, nfr[name], r.collection_date)
    tracks = {f"H3K27me3{g}{i}.bw": bw_profile(BW.format(g, i), length) for g in ["ctrl", "mut"] for i in range(1, 5)}
    keep = np.ones(length // BIN, dtype=bool)
    for v in list(libs.values()) + list(tracks.values()):
        keep &= np.isfinite(v)
    L = pd.DataFrame({k: v[keep] for k, v in libs.items()})
    T = pd.DataFrame({k: v[keep] for k, v in tracks.items()})
    keep2 = (L.sum(axis=1) > 0) | (T.sum(axis=1) > 0)
    L, T = L[keep2], T[keep2]
    lL, lT = np.log1p(L), np.log1p(T)

    def centre(X, by):
        Y = X.copy()
        for g in ["trl", "ut"]:
            cols = [c for c in X.columns if (g in c.lower())]
            Y[cols] = X[cols].sub(X[cols].mean(axis=1), axis=0)
        return Y
    rows = []
    cL, cT = centre(lL, None), centre(lT, None)
    for tk in T.columns:
        for lb in L.columns:
            rows.append({"track": tk, "library": lb, "run": m.loc[lb, "run_accession"], "date": m.loc[lb, "collection_date"],
                         "r_raw": np.corrcoef(T[tk], L[lb])[0, 1], "r_log": np.corrcoef(lT[tk], lL[lb])[0, 1],
                         "r_centred_log": np.corrcoef(cT[tk], cL[lb])[0, 1]})
    R = pd.DataFrame(rows)
    R.to_csv(prefix + "_pairs.tsv", sep="\t", index=False)
    best = []
    for tk, g in R.groupby("track"):
        for col in ["r_log", "r_centred_log"]:
            gs = g.sort_values(col, ascending=False)
            best.append({"track": tk, "metric": col, "best_library": gs.iloc[0].library, "best_r": gs.iloc[0][col],
                         "best_date": gs.iloc[0].date, "second_library": gs.iloc[1].library, "second_r": gs.iloc[1][col]})
    B = pd.DataFrame(best)
    B.to_csv(prefix + "_best.tsv", sep="\t", index=False)
    print(B.to_string())
    print("bins used", len(L))
    log("end")


if __name__ == "__main__":
    main(sys.argv[1])
