# research/reviews/opus_audit/code_main/verify/code/verify_temporal.py
"""Independent re-implementation (verifier of unit code_main) of the O2 temporal_order summary.

Checks:
  A. Recount P12 libraries from the Opus half-pair parquets with an independent counter
     (interleaved-edge searchsorted, not per-peak searchsorted) and compare with the original
     peak_counts.tsv.gz / libraries.tsv readable totals (validates the counter).
  B. Recount the same P12 libraries from all-pair parquets built by other routes
     (H3K27ac: Astra work/retained/fragments/original; H2AK119ub: other_assays scratch).
  C. Recompute the 36-split held-out group means (canonical / neither) for p12_ub, p12_ac,
     ctrl_dev_ub, ctrl_dev_ac with (i) original counts, (ii) all-pair P12 counts, and
     ctrl_dev from (a) all adult controls (original definition) and (b) held-out-date controls only.
Adult counts are taken from the original peak_counts.tsv.gz (unchanged by CM-F1).
Usage: python verify_temporal.py OUTDIR
"""
import itertools
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

R = Path("/data2/codex/research/investigations/temporal_order/results")
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PEAKS = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
HALF = Path("/data2/codex/work/retained/opus/fragments")
FULL = {"ac": Path("/data2/codex/work/retained/fragments/original"),
        "ub": Path("/data2/codex/work/scratch/opus/other_assays/fragments")}
CH = list(range(1, 20))


def log(*a):
    print(datetime.now(timezone.utc).strftime("%H:%M:%S"), *a, flush=True)


def load_peaks():
    p = pd.read_csv(PEAKS, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    p = p[p.chrom.isin([f"chr{i}" for i in CH])].copy()
    p["id"] = p.chrom + ":" + p.start.astype(str) + "-" + p.end.astype(str)
    return p


def recount(path, peaks, lab):
    """Return (Series of counts indexed by peak id, readable total)."""
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30]
    t = t.drop_duplicates(["ch", "left", "span"])
    out, readable = [], 0
    for c in CH:
        sub = t[t.ch == c]
        mid = sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2
        L = lab[f"chr{c}"]
        readable += int((L[np.minimum(mid // 50, L.size - 1)] < 7).sum())
        pc = peaks[peaks.chrom == f"chr{c}"].sort_values("start")
        edges = np.empty(2 * len(pc), dtype=np.int64)
        edges[0::2] = pc.start.to_numpy()
        edges[1::2] = pc.end.to_numpy()
        if np.any(np.diff(edges) < 0):
            raise ValueError("overlapping peaks; interleaved-edge counter invalid")
        k = np.searchsorted(edges, mid, side="right")
        inside = (k % 2) == 1
        cnt = np.bincount((k[inside] - 1) // 2, minlength=len(pc))
        out.append(pd.Series(cnt, index=pc.id.to_numpy()))
    return pd.concat(out), readable


def effect(cpm, lib, names):
    s = lib[lib.name.isin(names)]
    vals = []
    for _, g in s.groupby("date"):
        if set(g.genotype) != {"ctrl", "mut"}:
            continue
        vals.append(np.log2(cpm[g[g.genotype == "mut"].name].mean(axis=1))
                    - np.log2(cpm[g[g.genotype == "ctrl"].name].mean(axis=1)))
    return pd.concat(vals, axis=1).mean(axis=1)


def summarize(C, lib, tag):
    cpm = (C + 0.5) / lib.set_index("name").readable_total * 1e6

    def nm(mark, age, dates=None, geno=None):
        s = lib[(lib.mark == mark) & (lib.age == age)]
        if dates is not None:
            s = s[s.date.isin(dates)]
        if geno is not None:
            s = s[s.genotype == geno]
        return list(s.name)

    p12 = {m: effect(cpm, lib, nm(m, "P12")) for m in ["ub", "ac"]}
    p12c = {m: np.log2(cpm[nm(m, "P12", geno="ctrl")].mean(axis=1)) for m in ["ub", "ac"]}
    dev_all = {m: np.log2(cpm[nm(m, "adult", geno="ctrl")].mean(axis=1)) - p12c[m] for m in ["ub", "ac"]}
    base_ok = (C[nm("ub", "adult")].sum(axis=1) >= 60) & (C[nm("ac", "adult")].sum(axis=1) >= 60)
    udates = sorted(lib[(lib.mark == "ub") & (lib.age == "adult")].date.unique())
    adates = sorted(lib[(lib.mark == "ac") & (lib.age == "adult")].date.unique())
    rows = []
    for su in itertools.combinations(udates, 2):
        hu = [d for d in udates if d not in su]
        for sa in list(itertools.combinations(adates, 1)) + list(itertools.combinations(adates, 2)):
            ha = [d for d in adates if d not in sa]
            sub_ = effect(cpm, lib, nm("ub", "adult", su))
            sac = effect(cpm, lib, nm("ac", "adult", sa))
            dev_held = {"ub": np.log2(cpm[nm("ub", "adult", hu, "ctrl")].mean(axis=1)) - p12c["ub"],
                        "ac": np.log2(cpm[nm("ac", "adult", ha, "ctrl")].mean(axis=1)) - p12c["ac"]}
            groups = {"canonical": (sub_ >= 0.5) & (sac <= -0.5),
                      "neither": (sub_.abs() < 0.15) & (sac.abs() < 0.15)}
            for g, m in groups.items():
                m = m & base_ok
                rows.append({"tag": tag, "group": g, "n": int(m.sum()),
                             "p12_ub": p12["ub"][m].mean(), "p12_ac": p12["ac"][m].mean(),
                             "dev_ub_all": dev_all["ub"][m].mean(), "dev_ac_all": dev_all["ac"][m].mean(),
                             "dev_ub_held": dev_held["ub"][m].mean(), "dev_ac_held": dev_held["ac"][m].mean()})
    return pd.DataFrame(rows)


def main(outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    log("start")
    C0 = pd.read_csv(R / "peak_counts.tsv.gz", sep="\t", index_col=0)
    lib0 = pd.read_csv(R / "libraries.tsv", sep="\t", dtype={"date": str})
    peaks = load_peaks()
    z = np.load(LAB)
    lab = {f"chr{c}": z[f"lab_chr{c}"] for c in CH}
    p12names = list(lib0[lib0.age == "P12"].name)
    # A: validate counter on half files
    chk = []
    Cfull = C0.copy()
    lib1 = lib0.copy()
    for n in p12names:
        c_half, r_half = recount(HALF / f"{n}.parquet", peaks, lab)
        c_half = c_half.reindex(C0.index)
        maxdiff = int((c_half - C0[n]).abs().max())
        r_orig = int(lib0.set_index("name").loc[n, "readable_total"])
        mark = "ub" if n.startswith("H2AK119ub") else "ac"
        c_full, r_full = recount(FULL[mark] / f"{n}.parquet", peaks, lab)
        c_full = c_full.reindex(C0.index)
        Cfull[n] = c_full
        lib1.loc[lib1.name == n, "readable_total"] = r_full
        chk.append({"library": n, "half_vs_original_maxdiff": maxdiff, "half_readable": r_half,
                    "orig_readable": r_orig, "full_readable": r_full, "full_over_half_readable": r_full / r_half,
                    "full_over_half_peaksum": c_full.sum() / c_half.sum()})
        log(n, "done", chk[-1])
    pd.DataFrame(chk).to_csv(out / "verify_temporal_counter_check.tsv", sep="\t", index=False)
    S = pd.concat([summarize(C0, lib0, "original_half_pairs"), summarize(Cfull, lib1, "all_pairs")])
    S.to_csv(out / "verify_temporal_splits.tsv", sep="\t", index=False)
    agg = S.groupby(["tag", "group"]).agg(["mean", "min", "max"])
    agg.to_csv(out / "verify_temporal_summary.tsv", sep="\t")
    print(S.groupby(["tag", "group"]).mean().round(4).to_string())
    log("end")


if __name__ == "__main__":
    main(sys.argv[1])
