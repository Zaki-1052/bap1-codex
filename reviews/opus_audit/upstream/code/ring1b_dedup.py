# research/reviews/opus_audit/upstream/code/ring1b_dedup.py
"""Audit check (upstream unit, item 2 follow-up): RING1B libraries are duplicate-saturated and the
saturation differs within pairs. Under the O1/O3 rule (MAPQ>=30, drop duplicate (ch,left,span)),
coordinate collapsing removes proportionally more fragments from dense regions, which points the same
way as 'RING1B depleted from targets'. This reruns the RING1B O3 quantities on FULL-PAIR files
(work/retained/polycomb/bam_fragments, pairs.cpp route) with and without duplicate collapsing, and on
Opus's half-pair files (archived route) for anchoring:
  * unit-paired class effects and me3_only - quiet, active - quiet (unmatched, O1 style)
  * O3 matched contrasts (compartment_matched logic, via compartment_cre.matched)
  * per-pair unique fractions and their within-pair gap vs the per-pair effects
Uses compartment_axis.bin_annotations() unchanged (imported).
Outputs: results/ring1b_dedup_{libraries,unit_effects,matched}.tsv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("compartment_axis", "/data2/codex/research/investigations/ub_composition/code/compartment_axis.py")
ca = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ca)
sys.path.insert(0, str(HERE))
from compartment_cre import matched  # noqa: E402

BIN = 50
OUT = HERE.parent / "results"
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only", "unreadable"]
FULL = Path("/data2/codex/work/retained/polycomb/bam_fragments")
HALF = Path("/data2/codex/work/retained/opus/fragments")
MAP = {"RING1B_260810_1_ctrl": "Ring1Bctrl1", "RING1B_260810_3_ctrl": "Ring1Bctrl2", "RING1B_260810_5_ctrl": "Ring1Bctrl3",
       "RING1B_260430_9_ctrl": "Ring1Bctrl4", "RING1B_260810_2_mut": "Ring1Bmut1", "RING1B_260810_4_mut": "Ring1Bmut2",
       "RING1B_260810_6_mut": "Ring1Bmut3", "RING1B_260430_10_mut": "Ring1Bmut4"}


def count(path, ann, dedup):
    t = pq.read_table(path, columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30]
    n_q30 = len(t)
    if dedup:
        t = t.drop_duplicates(["ch", "left", "span"])
    tot = np.zeros((8, 256, 6), dtype=np.int64)
    for ch, sub in t.groupby("ch"):
        c = f"chr{int(ch)}"
        lab, qa, qp, ds = ann[c]
        b = np.minimum((sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2) // BIN, lab.size - 1)
        np.add.at(tot, (lab[b], qa[b], ds[b]), 1)
    return tot, n_q30, len(t)


def main():
    ann = ca.bin_annotations()
    rows, libs = [], []
    for stem, ps in MAP.items():
        _, run, idx, g = stem.split("_")
        unit = f"{run}_pair{(int(idx) + 1) // 2}"
        for version, path, dedup in [("half_dedup", HALF / f"{stem}.parquet", True),
                                     ("full_dedup", FULL / f"{ps}.parquet", True),
                                     ("full_nodedup", FULL / f"{ps}.parquet", False)]:
            tot, n_q30, n_used = count(path, ann, dedup)
            libs.append({"name": stem, "unit": unit, "genotype": g, "version": version, "n_q30": n_q30,
                         "n_used": n_used, "unique_frac": n_used / n_q30})
            for ci, qi, di in np.argwhere(tot > 0):
                rows.append({"name": stem, "mark": "ring1b", "age": "adult", "unit": unit, "genotype": g,
                             "version": version, "cls": CLASSES[ci], "pcq": int(qi) if qi < 255 else -1,
                             "dist": ca.DIST_LAB[di], "n": int(tot[ci, qi, di])})
            print(stem, version, n_q30, n_used, flush=True)
    L = pd.DataFrame(libs)
    L.to_csv(OUT / "ring1b_dedup_libraries.tsv", sep="\t", index=False)
    C = pd.DataFrame(rows)
    T = pd.read_csv("/data2/codex/research/investigations/ub_composition/compartment/territory_bins.tsv", sep="\t")
    eff, mats = [], []
    for version, sub in C[C.cls != "unreadable"].groupby("version"):
        tot = sub.groupby("name").n.sum()
        cls = sub.assign(cls2=sub.cls.replace({"quiet_inter": "quiet", "quiet_genic": "quiet"})).groupby(["name", "unit", "genotype", "cls2"]).n.sum().reset_index()
        cls["l"] = np.log2(cls.n / cls.name.map(tot))
        m = cls.groupby(["unit", "genotype", "cls2"]).l.mean().unstack("genotype")
        e = (m["mut"] - m["ctrl"]).unstack("cls2")
        e["me3_only_minus_quiet"] = e["me3_only"] - e["quiet"]
        e["active_minus_quiet"] = e["active"] - e["quiet"]
        e = e.reset_index().assign(version=version)
        eff.append(e)
        mats.append(matched(sub[sub.pcq >= 0], T).assign(version=version))
    E = pd.concat(eff)
    u = L.pivot_table(index=["unit", "version"], columns="genotype", values="unique_frac").reset_index()
    u["log2_unique_frac_mut_over_ctrl"] = np.log2(u["mut"] / u["ctrl"])
    E = E.merge(u[["unit", "version", "log2_unique_frac_mut_over_ctrl"]], on=["unit", "version"], how="left")
    E.to_csv(OUT / "ring1b_dedup_unit_effects.tsv", sep="\t", index=False)
    M = pd.concat(mats)
    M.to_csv(OUT / "ring1b_dedup_matched.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(L.round(4).to_string(index=False))
    print(E[["version", "unit", "quiet", "me3_only", "active", "ub_other", "me3_only_minus_quiet", "active_minus_quiet",
             "log2_unique_frac_mut_over_ctrl"]].round(4).to_string(index=False))
    print(E.groupby("version")[["me3_only_minus_quiet", "active_minus_quiet"]].mean().round(4))
    for v, g in E.groupby("version"):
        print(v, "Pearson r(unique-fraction gap, me3_only-quiet) over 4 pairs:",
              round(np.corrcoef(g.log2_unique_frac_mut_over_ctrl, g.me3_only_minus_quiet)[0, 1], 3),
              "| r(gap, active-quiet):", round(np.corrcoef(g.log2_unique_frac_mut_over_ctrl, g.active_minus_quiet)[0, 1], 3))
    print(M[M.focal.isin(["me3_only", "active"])].pivot_table(index=["focal", "version"], columns="pc", values="mean").round(4).to_string())
    print(M[M.focal.isin(["me3_only", "active"])].pivot_table(index=["focal", "version"], columns="pc", values="n_neg").to_string())


if __name__ == "__main__":
    main()
