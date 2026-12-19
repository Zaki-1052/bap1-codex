# research/reviews/opus_audit/upstream/verify/code/o2_recompute.py
"""Verifier check V3b (UP1): O2 held-out group summary with half-pair vs full-pair P12 libraries.

My own implementation of the O2 definitions written in the docstring of
investigations/temporal_order/code/temporal.py (that module is not imported or run):
  units      control adult H3K27ac consensus peaks (Epi/K27ac_ctrl.bed, chr1-19)
  counts     unique (ch,left,span) MAPQ>=30 fragments with start <= midpoint < end,
             midpoint = left + span//2
  denominator  fragments whose midpoint 50 bp bin has label code < 7 (readable)
  cpm        (count + 0.5) / denominator * 1e6
  effect     mean over collection dates (both genotypes present) of log2 mean mut cpm - log2 mean ctrl cpm
  ctrl dev   log2 mean adult ctrl cpm - log2 mean P12 ctrl cpm (all controls of the mark)
  base_ok    adult ub counts summed >= 60 and adult ac counts summed >= 60
  splits     ub adult dates 2 selecting / 2 held out; ac adult dates 1 or 2 selecting / rest held out
  groups     canonical: sel_ub >= 0.5 & sel_ac <= -0.5; neither: |sel_ub| < 0.15 & |sel_ac| < 0.15; etc.
  summary    mean over splits with n >= 20
P12 libraries: either Opus's half-pair parquets (anchor; must reproduce the archived
heldout_summary.tsv) or my full-pair parquets from fullpair_extract.py.
Usage: python -B o2_recompute.py OUTDIR
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PEAKS = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
PUB = Path("/data2/codex/work/retained/fragments")
HALF = Path("/data2/codex/work/retained/opus/fragments")
FULL = Path("/data2/codex/work/scratch/opus_audit/upstream_verify/frag")
ARCHIVE = "/data2/codex/research/investigations/temporal_order/results/heldout_summary.tsv"
CHR = [f"chr{i}" for i in range(1, 20)]


def peak_table():
    p = pd.read_csv(PEAKS, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    return p[p.chrom.isin(CHR)].reset_index(drop=True)


def counts(path, peaks, lab):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    out = np.zeros(len(peaks), dtype=np.int64)
    readable = 0
    for ci, c in enumerate(CHR, start=1):
        mid = np.sort(t.left[t.ch == ci].to_numpy(np.int64) + t.span[t.ch == ci].to_numpy(np.int64) // 2)
        L = lab[c]
        readable += int((L[np.minimum(mid // 50, L.size - 1)] < 7).sum())
        idx = np.flatnonzero(peaks.chrom.to_numpy() == c)
        st = peaks.start.to_numpy()[idx]
        en = peaks.end.to_numpy()[idx]
        out[idx] = np.searchsorted(mid, en, side="left") - np.searchsorted(mid, st, side="left")
    return out, readable


def library_table():
    m = pd.read_csv(META, sep="\t", dtype=str)
    rows = []
    for _, r in m.iterrows():
        n = r.public_name
        if n.startswith(("H2AK119ubLate", "H3K27acLate")):
            rows.append((n, "adult", str(PUB / f"{r.run_accession}.parquet"), str(PUB / f"{r.run_accession}.parquet")))
        elif n.startswith(("H2AK119ubEarly", "H3K27acEarly")):
            rows.append((n, "P12", str(HALF / f"{n}.parquet"), str(FULL / f"{n}.parquet")))
        else:
            continue
    df = pd.DataFrame(rows, columns=["name", "age", "half_path", "full_path"])
    df["mark"] = np.where(df.name.str.startswith("H2AK119ub"), "ub", "ac")
    df["genotype"] = np.where(df.name.str.contains("Mut"), "mut", "ctrl")
    df["date"] = df.name.map(m.set_index("public_name").collection_date)
    for p in list(df.half_path) + list(df.full_path):
        if not Path(p).exists():
            raise FileNotFoundError(p)
    return df


def effect(cpm, libs, names):
    sub = libs[libs.name.isin(names)]
    vals = []
    for _, g in sub.groupby("date"):
        if set(g.genotype) != {"ctrl", "mut"}:
            continue
        vals.append(np.log2(cpm[list(g[g.genotype == "mut"].name)].mean(axis=1))
                    - np.log2(cpm[list(g[g.genotype == "ctrl"].name)].mean(axis=1)))
    if not vals:
        raise ValueError("no paired dates")
    return pd.concat(vals, axis=1).mean(axis=1)


def summarize(C, tot, libs):
    cpm = (C + 0.5) / pd.Series(tot) * 1e6

    def nm(mark, age, dates=None, geno=None):
        s = libs[(libs.mark == mark) & (libs.age == age)]
        if dates is not None:
            s = s[s.date.isin(dates)]
        if geno is not None:
            s = s[s.genotype == geno]
        return list(s.name)

    ubd = sorted(libs[(libs.mark == "ub") & (libs.age == "adult")].date.unique())
    acd = sorted(libs[(libs.mark == "ac") & (libs.age == "adult")].date.unique())
    p12_ub = effect(cpm, libs, nm("ub", "P12"))
    p12_ac = effect(cpm, libs, nm("ac", "P12"))
    dev = {k: np.log2(cpm[nm(k, "adult", geno="ctrl")].mean(axis=1)) - np.log2(cpm[nm(k, "P12", geno="ctrl")].mean(axis=1))
           for k in ["ub", "ac"]}
    ok = (C[nm("ub", "adult")].sum(axis=1) >= 60) & (C[nm("ac", "adult")].sum(axis=1) >= 60)
    rows = []
    for su in itertools.combinations(ubd, 2):
        hu = [d for d in ubd if d not in su]
        for k in (1, 2):
            for sa in itertools.combinations(acd, k):
                ha = [d for d in acd if d not in sa]
                sel_ub, sel_ac = effect(cpm, libs, nm("ub", "adult", su)), effect(cpm, libs, nm("ac", "adult", sa))
                hold_ub, hold_ac = effect(cpm, libs, nm("ub", "adult", hu)), effect(cpm, libs, nm("ac", "adult", ha))
                groups = {"canonical_ubUp_acDown": (sel_ub >= 0.5) & (sel_ac <= -0.5),
                          "ubUp_acFlat": (sel_ub >= 0.5) & (sel_ac.abs() < 0.15),
                          "acDown_ubFlat": (sel_ac <= -0.5) & (sel_ub.abs() < 0.15),
                          "ubUp_acUp": (sel_ub >= 0.5) & (sel_ac >= 0.5),
                          "neither": (sel_ub.abs() < 0.15) & (sel_ac.abs() < 0.15)}
                for g, msk in groups.items():
                    msk = msk & ok
                    if msk.sum() < 20:
                        continue
                    rows.append({"group": g, "n": int(msk.sum()), "adult_ub_heldout": hold_ub[msk].mean(),
                                 "adult_ac_heldout": hold_ac[msk].mean(), "p12_ub": p12_ub[msk].mean(),
                                 "p12_ac": p12_ac[msk].mean(), "ctrl_dev_ub": dev["ub"][msk].mean(),
                                 "ctrl_dev_ac": dev["ac"][msk].mean()})
    R = pd.DataFrame(rows)
    return R.groupby("group").mean(), R


def main(outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    peaks = peak_table()
    z = np.load(LAB)
    lab = {c: z[f"lab_{c}"] for c in CHR}
    libs = library_table()
    cache = Path("/data2/codex/work/scratch/opus_audit/upstream_verify/o2_counts.parquet")
    if cache.exists():
        allc = pd.read_parquet(cache)
        tots = pd.read_csv(str(cache).replace(".parquet", "_tot.tsv"), sep="\t", index_col=0).iloc[:, 0].to_dict()
    else:
        cols, tots = {}, {}
        for _, r in libs.iterrows():
            for kind, path in [("half", r.half_path), ("full", r.full_path)]:
                if r.age == "adult" and kind == "full":
                    continue
                key = r["name"] if r.age == "adult" else f"{r['name']}|{kind}"
                cols[key], tots[key] = counts(path, peaks, lab)
                print(key, tots[key], int(cols[key].sum()), file=sys.stderr, flush=True)
        allc = pd.DataFrame(cols)
        allc.to_parquet(cache)
        pd.Series(tots).to_csv(str(cache).replace(".parquet", "_tot.tsv"), sep="\t")
    res = {}
    for kind in ["half", "full"]:
        C = pd.DataFrame({n: (allc[n] if a == "adult" else allc[f"{n}|{kind}"]) for n, a in zip(libs.name, libs.age)})
        tot = {n: (tots[n] if a == "adult" else tots[f"{n}|{kind}"]) for n, a in zip(libs.name, libs.age)}
        S, R = summarize(C, tot, libs)
        S.to_csv(out / f"o2_summary_{kind}.tsv", sep="\t")
        R.to_csv(out / f"o2_splits_{kind}.tsv", sep="\t", index=False)
        res[kind] = S
        print(f"== {kind}-pair P12 files")
        print(S.round(4).to_string())
    arch = pd.read_csv(ARCHIVE, sep="\t", header=[0, 1], index_col=0)
    arch = arch.xs("mean", axis=1, level=1)
    cols = ["n", "adult_ub_heldout", "adult_ac_heldout", "p12_ub", "p12_ac", "ctrl_dev_ub", "ctrl_dev_ac"]
    dif = (res["half"][cols] - arch.loc[res["half"].index, cols]).abs()
    print("max |half - archived heldout_summary| over groups and columns:", float(dif.to_numpy().max()))
    comp = pd.concat({"half": res["half"][cols], "full": res["full"][cols], "full_minus_half": res["full"][cols] - res["half"][cols]}, axis=1)
    comp.to_csv(out / "o2_half_vs_full.tsv", sep="\t")
    print(comp.round(4).to_string())
    # P12 library sizes, half vs full
    sz = pd.DataFrame({"half_readable": {n: tots[f"{n}|half"] for n in libs[libs.age == 'P12'].name},
                       "full_readable": {n: tots[f"{n}|full"] for n in libs[libs.age == 'P12'].name}})
    sz["ratio"] = sz.half_readable / sz.full_readable
    sz.to_csv(out / "o2_p12_readable_totals.tsv", sep="\t")
    print(sz.to_string())


if __name__ == "__main__":
    main(sys.argv[1])
