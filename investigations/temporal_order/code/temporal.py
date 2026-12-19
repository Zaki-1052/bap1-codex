# research/investigations/temporal_order/code/temporal.py
"""O2: Is the adult H2AK119ub gain / H3K27ac loss already present at P12 at the same elements?

Units: control adult H3K27ac consensus peaks (lab Func_annotation_v2 Epi K27ac_ctrl.bed).
Libraries: adult ub (12), adult ac (10), P12 ub (8), P12 ac (8). Unique MAPQ>=30 fragments,
midpoint counting. Share = count / readable-total (label classes 0-6, same as ub_composition).
Effect for a set of libraries = mean over dates of [log2 mean_mut CPM - log2 mean_ctrl CPM]
(CPM with a 0.5-count offset per library). Adult selection and adult measurement use disjoint
collection dates (two splits, both directions). P12 animals are independent of all adult ones.
Rerun December 19, 2026 (Opus closing audit): the P12 parquets in OWN were regenerated with the fixed
research/code/opus/bam_fragments.py (all proper pairs; the first version kept half), and the group
ctrl_dev_* columns use held-out-date adult controls (see the CM-F3 comment in main()).
"""
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

OUT = Path("/data2/codex/research/investigations/temporal_order/results")
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
PEAKS = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
PUB = Path("/data2/codex/work/retained/fragments")
OWN = Path("/data2/codex/work/retained/opus/fragments")
CHROMS = [f"chr{i}" for i in range(1, 20)]
BIN = 50


def libraries():
    m = pd.read_csv(META, sep="\t", dtype=str).set_index("public_name")
    libs = []
    for name in m.index:
        if name.startswith(("H2AK119ubLate", "H3K27acLate")):
            path = PUB / f"{m.loc[name, 'run_accession']}.parquet"
        elif name.startswith(("H2AK119ubEarly", "H3K27acEarly")):
            path = OWN / f"{name}.parquet"
        else:
            continue
        if not path.exists():
            raise FileNotFoundError(path)
        mark = "ub" if name.startswith("H2AK119ub") else "ac"
        age = "adult" if "Late" in name else "P12"
        libs.append({"name": name, "path": str(path), "mark": mark, "age": age,
                     "genotype": "mut" if "Mut" in name else "ctrl", "date": m.loc[name, "collection_date"]})
    return pd.DataFrame(libs)


def count(path, peaks_by_chr, lab):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    counts = []
    readable = 0
    for chrom in CHROMS:
        sub = t[t.ch == int(chrom[3:])]
        mid = sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2
        b = np.minimum(mid // BIN, lab[chrom].size - 1)
        readable += int((lab[chrom][b] < 7).sum())
        p = peaks_by_chr[chrom]
        mid.sort()
        lo = np.searchsorted(mid, p.start.to_numpy(), side="left")
        hi = np.searchsorted(mid, p.end.to_numpy(), side="left")
        counts.append(pd.Series(hi - lo, index=p.index))
    return pd.concat(counts), readable


def effect(cpm, meta, names):
    """mean over dates of log2(mean mut cpm) - log2(mean ctrl cpm); cpm already offset."""
    sub = meta[meta.name.isin(names)]
    vals = []
    for d, g in sub.groupby("date"):
        if set(g.genotype) != {"ctrl", "mut"}:
            continue
        mm = cpm[g[g.genotype == "mut"].name].mean(axis=1)
        mc = cpm[g[g.genotype == "ctrl"].name].mean(axis=1)
        vals.append(np.log2(mm) - np.log2(mc))
    if not vals:
        raise ValueError("no paired dates")
    return pd.concat(vals, axis=1).mean(axis=1), len(vals)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    peaks = pd.read_csv(PEAKS, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    peaks = peaks[peaks.chrom.isin(CHROMS)].reset_index(drop=True)
    peaks["id"] = peaks.chrom + ":" + peaks.start.astype(str) + "-" + peaks.end.astype(str)
    peaks_by_chr = {c: peaks[peaks.chrom == c].sort_values("start") for c in CHROMS}
    z = np.load(LAB)
    lab = {c: z[f"lab_{c}"] for c in CHROMS}
    meta = libraries()
    cnt, tot = {}, {}
    for _, r in meta.iterrows():
        c, t = count(r.path, peaks_by_chr, lab)
        cnt[r["name"]] = c
        tot[r["name"]] = t
    C = pd.DataFrame(cnt).loc[peaks.index]
    C.index = peaks.id
    C.to_csv(OUT / "peak_counts.tsv.gz", sep="\t")
    meta["readable_total"] = meta.name.map(tot)
    meta.to_csv(OUT / "libraries.tsv", sep="\t", index=False)
    cpm = (C + 0.5) / pd.Series(tot) * 1e6

    def names(mark, age, dates=None):
        s = meta[(meta.mark == mark) & (meta.age == age)]
        if dates is not None:
            s = s[s.date.isin(dates)]
        return list(s.name)

    ub_dates = sorted(meta[(meta.mark == "ub") & (meta.age == "adult")].date.unique())
    ac_dates = sorted(meta[(meta.mark == "ac") & (meta.age == "adult")].date.unique())
    # four-way adult splits: ub dates 2 vs 2, ac dates split so each half has >=1 paired date
    ub_splits = [s for s in itertools.combinations(ub_dates, 2)]
    ac_splits = [s for s in itertools.combinations(ac_dates, 1)] + [s for s in itertools.combinations(ac_dates, 2)]
    p12_ub, _ = effect(cpm, meta, names("ub", "P12"))
    p12_ac, _ = effect(cpm, meta, names("ac", "P12"))

    # control developmental change (adult ctrl vs P12 ctrl), log2 of mean CPM
    def dev_change(mark, adult_dates=None):
        a = cpm[[n for n in names(mark, "adult", adult_dates) if "Ctrl" in n]].mean(axis=1)
        p = cpm[[n for n in names(mark, "P12") if "Ctrl" in n]].mean(axis=1)
        return np.log2(a) - np.log2(p)
    # FIX, December 19, 2026 (Opus closing audit, code_main finding CM-F3): the group averages of the
    # developmental change in heldout_groups.tsv now use only the adult controls of the HELD-OUT dates
    # (hu for H2AK119ub, ha for H3K27ac; computed inside the split loop below). The first version used all
    # adult controls, including the controls of the selection dates on which the groups were defined
    # (sel_ub >= 0.5, sel_ac <= -0.5), which lets regression to the mean enter ctrl_dev.
    # `dev` (all adult controls) is kept only for the per-element full-data table element_effects.tsv.gz,
    # where no element is selected.
    dev = {mark: dev_change(mark) for mark in ["ub", "ac"]}
    base_ok = (C[names("ub", "adult")].sum(axis=1) >= 60) & (C[names("ac", "adult")].sum(axis=1) >= 60)
    rows = []
    for su in ub_splits:
        hu = tuple(d for d in ub_dates if d not in su)
        for sa in ac_splits:
            ha = tuple(d for d in ac_dates if d not in sa)
            sel_ub, _ = effect(cpm, meta, names("ub", "adult", su))
            sel_ac, _ = effect(cpm, meta, names("ac", "adult", sa))
            hold_ub, _ = effect(cpm, meta, names("ub", "adult", hu))
            hold_ac, _ = effect(cpm, meta, names("ac", "adult", ha))
            dev_h = {"ub": dev_change("ub", hu), "ac": dev_change("ac", ha)}  # held-out adult controls (CM-F3 fix)
            groups = {
                "canonical_ubUp_acDown": (sel_ub >= 0.5) & (sel_ac <= -0.5),
                "ubUp_acFlat": (sel_ub >= 0.5) & (sel_ac.abs() < 0.15),
                "acDown_ubFlat": (sel_ac <= -0.5) & (sel_ub.abs() < 0.15),
                "ubUp_acUp": (sel_ub >= 0.5) & (sel_ac >= 0.5),
                "neither": (sel_ub.abs() < 0.15) & (sel_ac.abs() < 0.15),
            }
            for gname, mask in groups.items():
                mask = mask & base_ok
                n = int(mask.sum())
                if n < 20:
                    rows.append({"ub_sel": "|".join(su), "ac_sel": "|".join(sa), "group": gname, "n": n})
                    continue
                rows.append({
                    "ub_sel": "|".join(su), "ac_sel": "|".join(sa), "group": gname, "n": n,
                    "adult_ub_heldout": hold_ub[mask].mean(), "adult_ac_heldout": hold_ac[mask].mean(),
                    "p12_ub": p12_ub[mask].mean(), "p12_ac": p12_ac[mask].mean(),
                    "ctrl_dev_ub": dev_h["ub"][mask].mean(), "ctrl_dev_ac": dev_h["ac"][mask].mean(),
                })
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "heldout_groups.tsv", sep="\t", index=False)
    summ = R.dropna().groupby("group")[["n", "adult_ub_heldout", "adult_ac_heldout", "p12_ub", "p12_ac", "ctrl_dev_ub", "ctrl_dev_ac"]].agg(["mean", "min", "max"])
    summ.to_csv(OUT / "heldout_summary.tsv", sep="\t")
    print(summ.round(3).to_string())
    # per-element full-data effects for later use
    full = pd.DataFrame({
        "adult_ub": effect(cpm, meta, names("ub", "adult"))[0], "adult_ac": effect(cpm, meta, names("ac", "adult"))[0],
        "p12_ub": p12_ub, "p12_ac": p12_ac, "ctrl_dev_ub": dev["ub"], "ctrl_dev_ac": dev["ac"],
        "ctrl_adult_ub_cpm": cpm[[n for n in names("ub", "adult") if "Ctrl" in n]].mean(axis=1),
        "ctrl_adult_ac_cpm": cpm[[n for n in names("ac", "adult") if "Ctrl" in n]].mean(axis=1),
        "base_ok": base_ok,
    })
    full.to_csv(OUT / "element_effects.tsv.gz", sep="\t")
    print(json.dumps({"libraries": len(meta), "elements": len(C), "base_ok": int(base_ok.sum())}))


if __name__ == "__main__":
    main()
