# research/reviews/opus_audit/align_filters/code/summarize_classes.py
"""Genotype effects per chromatin class under each read filter, and their change against the lab
settings.

Share of a class = class fragments / readable autosomal fragments (classes 0-6 of labels_50bp.npz).
Effect per pair = log2(pooled mutant share / pooled control share) within a pair (collection date
for public libraries; same-run replicate pair for lab BAMs). Filter delta = effect(setting) -
effect(F0) in the same pair (F0 = all MAPQ, duplicates kept = lab peaks and tracks); a second delta
against Q15 (DiffBind's default mapQCth with duplicates kept) is also written.
Inputs: code/libraries.tsv and the per-library classes_/qc_ tables from count_filters.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path("/data2/codex/research/reviews/opus_audit/align_filters")
CNT = Path("/data2/codex/work/scratch/opus_audit/align_filters/counts")
CLASSES = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
OVL = ["ov_up", "ov_down", "ov_invariant"]


def load():
    libs = pd.read_csv(HERE / "code/libraries.tsv", sep="\t")
    rows, qcs = [], []
    for r in libs.itertuples(index=False):
        f = CNT / f"classes_{r.lib}.tsv"
        if not f.exists():
            print(f"missing {f}", file=sys.stderr)
            continue
        c = pd.read_csv(f, sep="\t")
        c["mark"], c["genotype"], c["pair"] = r.mark, r.genotype, r.pair
        rows.append(c)
        q = pd.read_csv(CNT / f"qc_{r.lib}.tsv", sep="\t")
        q["mark"], q["genotype"], q["pair"], q["note"] = r.mark, r.genotype, r.pair, r.note
        qcs.append(q)
    return pd.concat(rows, ignore_index=True), pd.concat(qcs, ignore_index=True)


def effects(c):
    c = c.copy()
    c["n_readable"] = c[[f"n_{k}" for k in CLASSES]].sum(axis=1)
    c["n_quiet"] = c.n_quiet_inter + c.n_quiet_genic
    cols = [f"n_{k}" for k in CLASSES] + ["n_quiet"] + [f"n_{k}" for k in OVL]
    g = c.groupby(["mark", "setting", "pair", "genotype"])[cols + ["n_readable"]].sum()
    out = []
    for (mark, setting, pair), d in g.groupby(level=[0, 1, 2]):
        d = d.droplevel([0, 1, 2])
        if set(d.index) != {"mut", "ctrl"}:
            continue
        rec = {"mark": mark, "setting": setting, "pair": pair}
        for k in cols:
            sm = d.loc["mut", k] / d.loc["mut", "n_readable"]
            sc = d.loc["ctrl", k] / d.loc["ctrl", "n_readable"]
            rec[k[2:]] = np.log2(sm / sc)
            rec[f"ctrlshare_{k[2:]}"] = sc
        rec["me3_minus_quiet"] = rec["me3_only"] - rec["quiet"]
        out.append(rec)
    return pd.DataFrame(out)


def main():
    c, qc = load()
    e = effects(c)
    e.to_csv(HERE / "results/class_effects_by_pair.tsv", sep="\t", index=False)
    keys = ["quiet", "quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only",
            "ov_up", "ov_down", "me3_minus_quiet"]
    summ = []
    for base in ["F0", "Q15"]:
        b = e[e.setting == base].set_index(["mark", "pair"])[keys]
        for setting, d in e.groupby("setting"):
            d = d.set_index(["mark", "pair"])[keys]
            delta = d - b.reindex(d.index)
            for mark, dd in delta.groupby(level=0):
                eff = d.loc[mark]
                for k in keys:
                    summ.append({"baseline": base, "mark": mark, "setting": setting, "class": k,
                                 "n_pairs": len(dd), "effect_mean": eff[k].mean(),
                                 "delta_mean": dd[k].mean(), "delta_min": dd[k].min(), "delta_max": dd[k].max(),
                                 "delta_absmax": dd[k].abs().max()})
    s = pd.DataFrame(summ)
    s.to_csv(HERE / "results/class_filter_deltas.tsv", sep="\t", index=False)
    # compact table: effects at F0 (lab tracks), Q15 (DiffBind), Q30D (Opus primary)
    piv = s[(s.baseline == "F0") & s.setting.isin(["F0", "Q10", "Q15", "Q30", "D", "Q30D"])].pivot_table(
        index=["mark", "class"], columns="setting", values="effect_mean")[["F0", "Q10", "Q15", "Q30", "D", "Q30D"]]
    piv["Q30D_minus_F0"] = piv.Q30D - piv.F0
    piv.round(4).to_csv(HERE / "results/class_effects_compact.tsv", sep="\t")
    # where removed reads go: class composition of low-MAPQ (L10) fragments vs all (F0), controls pooled
    cc = c.copy()
    cc["n_readable"] = cc[[f"n_{k}" for k in CLASSES]].sum(axis=1)
    comp = []
    for (mark, setting), d in cc[cc.setting.isin(["F0", "L10", "L30"])].groupby(["mark", "setting"]):
        tot = d[[f"n_{k}" for k in CLASSES]].sum()
        comp.append({"mark": mark, "setting": setting, **(tot / tot.sum()).round(4).to_dict()})
    pd.DataFrame(comp).to_csv(HERE / "results/lowmapq_class_composition.tsv", sep="\t", index=False)
    # QC by genotype within pair
    qc.to_csv(HERE / "results/library_qc.tsv", sep="\t", index=False)
    qcols = ["frac_mapq_lt10", "frac_mapq_lt15", "frac_mapq_lt30", "dup_frac_allmapq", "frac_span_ge450",
             "frac_span_lt120", "median_span"]
    pq = qc.groupby(["mark", "pair", "genotype"])[qcols].mean().unstack("genotype")
    diff = pd.concat({k: pq[(k, "mut")] - pq[(k, "ctrl")] for k in qcols}, axis=1)
    diff.round(4).to_csv(HERE / "results/library_qc_mut_minus_ctrl_by_pair.tsv", sep="\t")
    g = qc.groupby(["mark", "genotype"])[qcols].mean().round(4)
    g.to_csv(HERE / "results/library_qc_by_genotype.tsv", sep="\t")
    print(g.to_string())
    print(piv.round(3).to_string())


if __name__ == "__main__":
    main()
