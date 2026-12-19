# research/reviews/opus_audit/code_delegates_1/verify/code/v5_offset_prediction.py
"""Verifier step V5: does the lab percentile rule predict the observed mutant offset better on a
share scale than on a per-fragment scale (tests F2)?

Independent of the delegate's coverage arrays and quantiles: fragment coverage is rebuilt here
from the public parquets (unique MAPQ>=30, each fragment adds 1 to every 50 bp bin it overlaps).
Lab rule (backup_backupnormalization.r): keep bins that are non-zero in at least one of the 12
libraries and not in the manual mask (mask bins start//50 .. end//50 inclusive, as trace_rnorm.py
converts the R 1-based rule); z99 = numpy linear quantile (R type 7). Autosomes only (the fragment
files have no chrX). Predicted offset per date = -(mean over mutants of log2(z99/D) - mean over
controls of log2(z99/D)) with D = readable coverage total (share scale; label != 7) or D = number
of unique fragments (per-fragment scale). Observed offset = lab_trace offset_summary.tsv
(total plotted-track signal, mut/ctrl), which this step does not recompute.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BIN = 50
FRAG = Path("/data2/codex/work/retained/fragments")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
MASK = "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"
STATS = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v1_library_stats.tsv")
OBS = Path("/data2/codex/research/investigations/ub_composition/lab_trace/results/offset_summary.tsv")


def main():
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "start", flush=True)
    lib = pd.read_csv(STATS, sep="\t")
    lib["genotype"] = np.where(lib.public_name.str.contains("Mut"), "mut", "ctrl")
    z = np.load(LABELS)
    sizes = {f"chr{i}": z[f"lab_chr{i}"].size for i in range(1, 20)}
    mask = pd.read_csv(MASK, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    cov = {c: np.zeros((nb, len(lib)), dtype=np.uint32) for c, nb in sizes.items()}
    for j, s in enumerate(lib.srr):
        t = pq.read_table(FRAG / f"{s}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        assert len(t) == lib.n_unique[j]
        for ch, sub in t.groupby("ch"):
            c = f"chr{int(ch)}"
            nb = sizes[c]
            b0 = sub.left.to_numpy(np.int64) // BIN
            b1 = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) - 1) // BIN + 1, nb)
            d = np.bincount(b0, minlength=nb + 1)[: nb + 1] - np.bincount(b1, minlength=nb + 1)[: nb + 1]
            cov[c][:, j] = np.cumsum(d[:nb])
        print(time.strftime("%H:%M:%S", time.gmtime()), s, flush=True)
    kept = []
    readable_tot = np.zeros(len(lib))
    for c, a in cov.items():
        m = np.zeros(a.shape[0], dtype=bool)
        for r in mask[mask.chrom == c].itertuples():
            m[r.start // BIN: min(r.end // BIN + 1, a.shape[0])] = True
        keep = (a.sum(1) > 0) & ~m
        kept.append(a[keep])
        readable_tot += a[z[f"lab_{c}"] != 7].sum(0)
    K = np.concatenate(kept)
    z99 = np.array([np.quantile(K[:, j].astype(np.float64), 0.99) for j in range(len(lib))])
    lib["z99"] = z99
    lib["readable_cov_total"] = readable_tot
    print(lib[["public_name", "collection_date", "z99", "readable_cov_total", "n_unique"]].to_string(index=False), flush=True)
    obs = pd.read_csv(OBS, sep="\t").set_index("date")
    rows = []
    for dt, g in lib.groupby("collection_date"):
        mu, ct = g[g.genotype == "mut"], g[g.genotype == "ctrl"]
        def pred(D):
            return -(np.log2(mu.z99 / mu[D]).mean() - np.log2(ct.z99 / ct[D]).mean())
        rows.append({"date": dt, "observed": obs.loc[dt].iloc[0], "pred_share": pred("readable_cov_total"),
                     "pred_per_fragment": pred("n_unique")})
    r = pd.DataFrame(rows)
    r["resid_share"] = r.observed - r.pred_share
    r["resid_per_fragment"] = r.observed - r.pred_per_fragment
    r.loc[len(r)] = {"date": "mean", **r.drop(columns="date").mean().to_dict()}
    rms = {k: float(np.sqrt((r.iloc[:4][k] ** 2).mean())) for k in ["resid_share", "resid_per_fragment"]}
    r.to_csv(sys.argv[1], sep="\t", index=False)
    lib.to_csv(sys.argv[2], sep="\t", index=False)
    print(r.round(4).to_string(index=False))
    print("RMS residual over dates:", {k: round(v, 4) for k, v in rms.items()})
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "done", flush=True)


if __name__ == "__main__":
    main()
