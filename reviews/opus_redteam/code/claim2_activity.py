# research/reviews/opus_redteam/code/claim2_activity.py
"""Claim 2 attack: does the H2AK119ub share gain at control H3K27ac elements, and its scaling with
control H3K27ac level, survive (a) a ratio-of-pooled-sums estimator, (b) fragment-length classes,
(c) width vs density stratification, (d) conditioning on control ub level, (e) the same test in other
marks (H3K27me1, H3K4me3, H3K27ac) from other animals, and (f) cell-type specificity of the element?

Inputs: element and histogram tables from count_all.py; temporal_order element_effects.tsv.gz (control
H3K27ac CPM per element, base_ok); lineage cre_coordinates.tsv.gz (Sarropoulos atlas marker CREs).
Effect for a group of elements on one date = log2[(sum mut counts / sum mut readable) / (sum ctrl counts /
sum ctrl readable)], readable totals taken within the same fragment-length class; mean over dates.
"""
from pathlib import Path

import numpy as np
import pandas as pd

S = Path("/data2/codex/work/scratch/opus/redteam")
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
ELEM = "/data2/codex/research/investigations/temporal_order/results/element_effects.tsv.gz"
CRE = "/data2/codex/research/investigations/lineage/results/cre_coordinates.tsv.gz"
LEN = ["sub", "mono", "di"]
log = open(OUT / "claim2_log.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.write(s + "\n")


def load():
    m = pd.read_csv(META, sep="\t", dtype=str)
    m = m[m.run_accession.isin([p.name[5:-7] for p in S.glob("counts/elem_*.tsv.gz")])].copy()
    m["mark"] = m.public_name.str.extract(r"^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3)")[0]
    m["genotype"] = np.where(m.public_name.str.contains("Mut"), "mut", "ctrl")
    m = m.rename(columns={"run_accession": "srr", "collection_date": "date"})[["srr", "public_name", "mark", "genotype", "date", "sex"]]
    E = {}
    for s in m.srr:
        d = pd.read_csv(S / f"counts/elem_{s}.tsv.gz", sep="\t").set_index("id").drop(columns="srr")
        d["body_all"] = d[[f"body_{k}" for k in LEN]].sum(axis=1)
        d["ring_all"] = d[[f"ring_{k}" for k in LEN]].sum(axis=1)
        E[s] = d
    T = pd.concat([pd.read_csv(S / f"counts/tot_{s}.tsv", sep="\t") for s in m.srr]).set_index("srr")
    T["readable_all"] = T.readable_total
    H = pd.concat([pd.read_csv(S / f"counts/hist_{s}.tsv", sep="\t") for s in m.srr])
    return m, E, T, H


def effect(m, E, T, mark, ids, col, totcol):
    vals = {}
    mm = m[m.mark == mark]
    for d, g in mm.groupby("date"):
        if set(g.genotype) != {"mut", "ctrl"}:
            continue
        r = {}
        for gt in ("mut", "ctrl"):
            libs = list(g[g.genotype == gt].srr)
            r[gt] = sum(E[s].loc[ids, col].sum() for s in libs) / sum(T.loc[s, totcol] for s in libs)
        vals[d] = np.log2(r["mut"] / r["ctrl"])
    return vals


def main():
    m, E, T, H = load()
    el = pd.read_csv(ELEM, sep="\t", index_col=0)
    el = el[el.base_ok]
    sp = el.index.str.extract(r"^(chr\d+):(\d+)-(\d+)$")
    el["chrom"] = sp[0].to_numpy()
    el["start"] = sp[1].astype(int).to_numpy()
    el["end"] = sp[2].astype(int).to_numpy()
    el["width"] = el.end - el.start
    el["ac_density"] = el.ctrl_adult_ac_cpm / (el.width / 1000)
    say(f"elements {len(el)}; width median {el.width.median():.0f}; Spearman(ac cpm, width) = "
        f"{el.ctrl_adult_ac_cpm.corr(el.width, method='spearman'):.2f}; Spearman(ac density, width) = "
        f"{el.ac_density.corr(el.width, method='spearman'):.2f}")

    # ---- fragment length by library
    H["cls"] = pd.cut(H.len_bin10, [-1, 119, 250, 10_000], labels=LEN)
    fl = H.groupby(["srr", "cls"], observed=True).n.sum().unstack()
    fl = fl.div(fl.sum(axis=1), axis=0)
    med = H.groupby("srr").apply(lambda g: np.interp(0.5, g.n.cumsum() / g.n.sum(), g.len_bin10 + 5), include_groups=False)
    fl["median_len"] = med
    fl = fl.join(m.set_index("srr")[["public_name", "mark", "genotype", "date", "sex"]])
    fl.round(4).to_csv(OUT / "claim2_fragment_length_by_library.tsv", sep="\t")
    ub = fl[fl.mark == "H2AK119ubLate"].sort_values(["date", "genotype"])
    say(ub[["public_name", "date", "sex", "sub", "mono", "di", "median_len"]].round(3).to_string())
    dd = ub.groupby(["date", "genotype"])[["sub", "median_len"]].mean().unstack()
    dd["sub_diff_mut_minus_ctrl"] = dd[("sub", "mut")] - dd[("sub", "ctrl")]
    dd["median_diff"] = dd[("median_len", "mut")] - dd[("median_len", "ctrl")]
    say(dd.round(3).to_string())

    # ---- decile tables
    def decile_table(stratifier, mark, groups=None, label=""):
        q = pd.qcut(stratifier, 10, labels=False)
        rows = []
        for k in range(10):
            ids = stratifier.index[q == k]
            r = {"decile": k + 1, "n": len(ids)}
            for col, tc in [("body_all", "readable_all")] + [(f"body_{x}", f"readable_{x}") for x in LEN] + \
                           [("ring_all", "readable_all"), ("ring_mono", "readable_mono")]:
                v = effect(m, E, T, mark, ids, col, tc)
                r[col] = np.mean(list(v.values()))
                if col == "body_all":
                    r.update({f"body_all_{d}": x for d, x in v.items()})
            rows.append(r)
        D = pd.DataFrame(rows)
        D.insert(0, "table", label)
        return D

    tabs = []
    for mark in ["H2AK119ubLate", "H3K27me1Late", "H3K4me3", "H3K27acLate"]:
        for nm, st in [("ac_cpm", el.ctrl_adult_ac_cpm), ("ac_density", el.ac_density)]:
            D = decile_table(st, mark, label=f"{mark} by control {nm} decile")
            tabs.append(D)
            say(f"\n{mark} by control {nm} decile (ratio of pooled sums, mean over dates)")
            say(D.drop(columns="table").round(3).to_string(index=False))
    pd.concat(tabs).to_csv(OUT / "claim2_decile_effects.tsv", sep="\t", index=False)

    # ---- width x density cross-stratification for ub
    el["w_t"] = pd.qcut(el.width, 3, labels=["narrow", "mid", "wide"])
    el["d_q"] = pd.qcut(el.ac_density, 5, labels=False)
    rows = []
    for w in ["narrow", "mid", "wide"]:
        for k in range(5):
            ids = el.index[(el.w_t == w) & (el.d_q == k)]
            if len(ids) < 50:
                continue
            v = effect(m, E, T, "H2AK119ubLate", ids, "body_all", "readable_all")
            rows.append({"width_tertile": w, "ac_density_quintile": k + 1, "n": len(ids), "ub_effect": np.mean(list(v.values())),
                         "ub_min_date": min(v.values()), "ub_max_date": max(v.values())})
    WD = pd.DataFrame(rows)
    say("\nub effect by width tertile x control ac density quintile")
    say(WD.round(3).to_string(index=False))
    WD.to_csv(OUT / "claim2_width_density.tsv", sep="\t", index=False)

    # ---- condition on control ub level (selected on dates A, measured on dates B)
    ubm = m[m.mark == "H2AK119ubLate"]
    A = ["2023-09-27", "2024-07-25"]; B = ["2024-01-03", "2025-05-14"]
    rows = []
    for sel, hold in [(A, B), (B, A)]:
        cl = ubm[ubm.date.isin(sel) & (ubm.genotype == "ctrl")].srr
        lvl = sum(E[s].loc[el.index, "body_all"] for s in cl) / sum(T.loc[s, "readable_all"] for s in cl) / (el.width / 1000)
        ut = pd.qcut(lvl.rank(method="first"), 3, labels=["low", "mid", "high"])
        acq = pd.qcut(el.ac_density, 5, labels=False)
        mh = m[(m.mark != "H2AK119ubLate") | m.date.isin(hold)]
        for u in ["low", "mid", "high"]:
            for k in range(5):
                ids = el.index[(ut == u) & (acq == k)]
                if len(ids) < 50:
                    continue
                v = effect(mh, E, T, "H2AK119ubLate", ids, "body_all", "readable_all")
                rows.append({"split": "|".join(sel), "ctrl_ub_tertile": u, "ac_density_quintile": k + 1, "n": len(ids),
                             "ub_effect_heldout": np.mean(list(v.values()))})
    UB = pd.DataFrame(rows)
    UBs = UB.groupby(["ctrl_ub_tertile", "ac_density_quintile"]).agg(n=("n", "mean"), ub=("ub_effect_heldout", "mean"),
                                                                       lo=("ub_effect_heldout", "min"), hi=("ub_effect_heldout", "max")).reset_index()
    say("\nheld-out ub effect by control ub tertile (selection dates) x control ac density quintile")
    say(UBs.round(3).to_string(index=False))
    UB.to_csv(OUT / "claim2_ub_level_by_ac.tsv", sep="\t", index=False)

    # ---- cell-type specificity of the element (Sarropoulos atlas marker CREs)
    cre = pd.read_csv(CRE, sep="\t", usecols=["chrom", "start", "end", "ref_type", "ref_fdr", "clean"])
    cre = cre[cre.ref_type.notna() & cre.clean]
    gran = {"GC_mature_P63", "GC_mature_P14", "GC_mature_P4P7", "GC_diff_P14", "GC_diff_P4P7", "GCP_postnatal"}
    nonrec = {"Microglia", "Oligodendrocyte", "OPC", "Interneuron_late", "astro_Bergmann", "astro_parenchymal",
              "astroblast_GCL", "PC", "Vascular"}
    cre["grp"] = np.where(cre.ref_type.isin(gran), "granule", np.where(cre.ref_type.isin(nonrec), "non_recombined", "other"))
    lab = pd.Series("none", index=el.index)
    for c, g in el.groupby("chrom"):
        cc = cre[cre.chrom == c]
        if cc.empty:
            continue
        cs, ce, cg = cc.start.to_numpy(), cc.end.to_numpy(), cc.grp.to_numpy()
        order = np.argsort(cs)
        cs, ce, cg = cs[order], ce[order], cg[order]
        for i, s, e in zip(g.index, g.start, g.end):
            j = np.searchsorted(cs, e)
            hit = set(cg[max(0, j - 50):j][ce[max(0, j - 50):j] > s])
            if len(hit) == 1:
                lab[i] = hit.pop()
            elif len(hit) > 1:
                lab[i] = "mixed"
    el["celltype"] = lab
    say("\nelement cell-type groups:", el.celltype.value_counts().to_dict())
    el["acq"] = pd.qcut(el.ac_density, 5, labels=False)
    rows = []
    for grp in ["granule", "non_recombined", "none"]:
        for k in range(5):
            ids = el.index[(el.celltype == grp) & (el.acq == k)]
            if len(ids) < 20:
                continue
            r = {"celltype": grp, "ac_density_quintile": k + 1, "n": len(ids)}
            for mark, key in [("H2AK119ubLate", "ub"), ("H3K27acLate", "ac"), ("H3K27me1Late", "me1")]:
                v = effect(m, E, T, mark, ids, "body_all", "readable_all")
                r[key] = np.mean(list(v.values()))
                r[f"{key}_min"] = min(v.values()); r[f"{key}_max"] = max(v.values())
            rows.append(r)
    CT = pd.DataFrame(rows)
    say("\neffects by element cell-type group x control ac density quintile")
    say(CT.round(3).to_string(index=False))
    CT.to_csv(OUT / "claim2_celltype.tsv", sep="\t", index=False)
    # pooled across quintiles with quintile-standardised weights (granule weights)
    for grp in ["granule", "non_recombined"]:
        sub = CT[CT.celltype == grp]
        say(f"{grp}: mean ub over quintiles {sub.ub.mean():+.3f}, ac {sub.ac.mean():+.3f}, me1 {sub.me1.mean():+.3f}")
    el[["chrom", "start", "end", "width", "ctrl_adult_ac_cpm", "ac_density", "celltype"]].to_csv(
        OUT / "claim2_elements.tsv.gz", sep="\t")
    log.close()


if __name__ == "__main__":
    main()
