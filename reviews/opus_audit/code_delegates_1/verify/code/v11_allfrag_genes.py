# research/reviews/opus_audit/code_delegates_1/verify/code/v11_allfrag_genes.py
"""Verifier step V11 (F1, like-for-like with OPUS_REPORT's all-fragment numbers).
mode 'one SRR': readable coverage total for ALL autosomal fragments (no MAPQ/dup filter), each fragment
adding 1 per overlapped 50 bp bin with label != 7; written to scratch.
mode 'stats': divide the delegate's region_sums_<set>_frag_all by these totals and report per-region
median log2(mean mut/mean ctrl), fraction negative and ratio of sums (6 v 6, mean over dates)."""
import sys
import numpy as np, pandas as pd, pyarrow.parquet as pq
S = "/data2/codex/work/scratch/opus_audit/code_delegates_1_verify"
V = "/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results"
LT = "/data2/codex/research/investigations/ub_composition/lab_trace/results"
if sys.argv[1] == "one":
    s = sys.argv[2]
    z = np.load("/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz")
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{s}.parquet", columns=["ch", "left", "span"]).to_pandas()
    tot = 0
    for ch, sub in t.groupby("ch"):
        lab = z[f"lab_chr{int(ch)}"]
        cs = np.concatenate([[0], np.cumsum((lab != 7).astype(np.int64))])
        b0 = sub.left.to_numpy(np.int64) // 50
        b1 = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) - 1) // 50 + 1, lab.size)
        tot += int((cs[b1] - cs[b0]).sum())
    open(f"{S}/{s}.allcov.txt", "w").write(f"{s}\t{len(t)}\t{tot}\n")
else:
    lib = pd.read_csv(f"{V}/v1_library_stats.tsv", sep="\t")
    lib["lib"] = lib.public_name.str.replace("H2AK119ubLate", "", regex=False)
    lib["allcov"] = [int(open(f"{S}/{s}.allcov.txt").read().split()[2]) for s in lib.srr]
    lib = lib.set_index("lib")
    C = [f"Ctrl{i}" for i in range(1, 7)]; M = [f"Mut{i}" for i in range(1, 7)]
    rows = []
    for st in ["me3late", "pcgenes", "quietwin"]:
        d = pd.read_csv(f"{LT}/region_sums_{st}_frag_all.tsv.gz", sep="\t").drop_duplicates(["chrom", "start", "end"])
        for name, den in [("per_fragment(original)", lib.n_all), ("readable_cov_share", lib.allcov)]:
            x = d[C + M] / den[C + M].to_numpy() * 1e6
            mc, mm = x[C].mean(1), x[M].mean(1)
            ok = (mc > 0) & (mm > 0)
            lfc = np.log2(mm[ok] / mc[ok])
            s_ = x.sum()
            per = []
            for dt, g in lib.groupby("collection_date"):
                mu = [l for l in g.index if l.startswith("Mut")]; ct = [l for l in g.index if l.startswith("Ctrl")]
                per.append(np.log2(s_[mu]).mean() - np.log2(s_[ct]).mean())
            rows.append({"set": st, "scale": name, "n_tested": int(ok.sum()), "median": float(lfc.median()),
                         "frac_neg": float((lfc < 0).mean()), "ros_6v6": float(np.log2(s_[M].mean() / s_[C].mean())),
                         "ros_mean_dates": float(np.mean(per))})
    o = pd.DataFrame(rows); o.to_csv(f"{V}/v11_allfrag_genes.tsv", sep="\t", index=False)
    print(lib[["n_all", "allcov"]]); print(o.round(4).to_string(index=False))
