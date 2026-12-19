# research/reviews/opus_audit/code_delegates_1/verify/code/v2_region_midpoint_stats.py
"""Verifier step V2: region statistics on a fragment-midpoint share scale (tests F1).

The auditor's F1 says the lab_trace "depth" region scale (fragment-bin coverage / fragment
count) is biased by per-library coverage per fragment, and proposes coverage / readable coverage.
This script uses a third, independent definition: the number of unique MAPQ>=30 fragments whose
midpoint bin lies in the region's bins, divided by the library's readable midpoint total (the
same share definition as composition.py's class shares). Region coordinates are taken from the
delegate's region_sums_<set>_frag_q30u.tsv.gz files (coordinates only; their values are not used),
deduplicated on (chrom, start, end) as in region_stats.py. Bins: [start//50, (end-1)//50 + 1).
Genotype and collection date come from public_metadata.tsv.

Statistics (as defined in region_stats.py):
  per region log2(mean mut / mean ctrl) over regions with both means > 0: median, fraction < 0;
  ratio of sums 6 v 6: log2(mean over mut of sum / mean over ctrl of sum);
  per date: mean log2(sum) over mutants minus mean log2(sum) over controls; mean over dates.
Denominators: 'readable' = readable midpoints (label != 7); 'unique' = all unique q30 fragments.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

BIN = 50
MID = Path("/data2/codex/work/scratch/opus_audit/code_delegates_1_verify/mid")
RES = Path("/data2/codex/research/investigations/ub_composition/lab_trace/results")
STATS = Path("/data2/codex/research/reviews/opus_audit/code_delegates_1/verify/results/v1_library_stats.tsv")


def region_counts(reg, mids):
    out = np.zeros((len(reg), len(mids)), dtype=np.int64)
    for c, sub in reg.groupby("chrom"):
        idx = sub.index.to_numpy()
        b0 = (sub.start.to_numpy(np.int64) // BIN)
        b1 = ((sub.end.to_numpy(np.int64) - 1) // BIN + 1)
        for j, m in enumerate(mids):
            cs = np.concatenate([[0], np.cumsum(m[c].astype(np.int64))])
            b1c = np.minimum(b1, cs.size - 1)
            out[idx, j] = cs[b1c] - cs[b0]
    return out


def stats(x, lib):
    ctrl = lib.genotype == "ctrl"
    mut = lib.genotype == "mut"
    mc, mm = x[:, ctrl.to_numpy()].mean(1), x[:, mut.to_numpy()].mean(1)
    ok = (mc > 0) & (mm > 0)
    lfc = np.log2(mm[ok] / mc[ok])
    sums = x.sum(0)
    per = []
    for d, g in lib.groupby("date"):
        mu = g.index[g.genotype == "mut"]
        ct = g.index[g.genotype == "ctrl"]
        per.append(np.log2(sums[mu]).mean() - np.log2(sums[ct]).mean())
    return {"n_tested": int(ok.sum()), "median_lfc": float(np.median(lfc)), "frac_negative": float((lfc < 0).mean()),
            "ros_6v6": float(np.log2(sums[mut.to_numpy()].mean() / sums[ctrl.to_numpy()].mean())),
            "ros_mean_dates": float(np.mean(per)), "ros_per_date": ";".join(f"{v:+.3f}" for v in per)}


def main():
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "start", flush=True)
    lib = pd.read_csv(STATS, sep="\t")
    lib["genotype"] = np.where(lib.public_name.str.contains("Mut"), "mut", "ctrl")
    lib["date"] = lib.collection_date
    lib = lib.sort_values(["date", "genotype", "public_name"]).reset_index(drop=True)
    print(lib[["srr", "public_name", "date", "genotype"]].to_string(index=False))
    mids = []
    for s in lib.srr:
        z = np.load(MID / f"{s}.npz")
        mids.append({k: z[k] for k in z.files})
    rows = []
    for st in ["me3late", "me3ctrl", "pcgenes", "quietwin"]:
        reg = pd.read_csv(RES / f"region_sums_{st}_frag_q30u.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])
        n0 = len(reg)
        reg = reg.drop_duplicates(["chrom", "start", "end"]).reset_index(drop=True)
        cnt = region_counts(reg, mids)
        np.save(Path(sys.argv[1]) / f"v2_counts_{st}.npy", cnt)
        reg.to_csv(Path(sys.argv[1]) / f"v2_regions_{st}.tsv.gz", sep="\t", index=False)
        for den in ["readable", "unique"]:
            d = lib.n_readable_mid.to_numpy() if den == "readable" else lib.n_unique.to_numpy()
            x = cnt / (d / 1e6)
            r = {"set": st, "rows_in_file": n0, "n_regions": len(reg), "denominator": den}
            r.update(stats(x, lib))
            rows.append(r)
            print(r, flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(Path(sys.argv[2]), sep="\t", index=False)
    print(out.round(4).to_string(index=False))
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "done", flush=True)


if __name__ == "__main__":
    main()
