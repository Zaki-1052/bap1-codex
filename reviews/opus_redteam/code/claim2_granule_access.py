# research/reviews/opus_redteam/code/claim2_granule_access.py
"""Claim 2, cell-autonomy check. Does the H2AK119ub share gain at control H3K27ac elements scale with the
element's bulk H3K27ac even where mature granule neurons (the Bap1-deleted cells) have no accessibility?

Uses the Sarropoulos et al. single-nucleus ATAC atlas as summed in work/retained/lineage (counts.i4,
466 type-by-sample pseudobulks x 261,642 CREs; CRE coordinates and `order` index in lineage
cre_coordinates.tsv.gz). For each control H3K27ac element, take the overlapping CREs and record P63 mature
granule CPM (GC_mature_P63, F+M summed) and P63 non-recombined CPM (interneurons, glia, microglia, OPC,
oligodendrocytes, Purkinje, vascular; each type normalised to its own depth, then the max across types).
Groups: granule_off_other_on (granule CPM below the 25th percentile of element-overlapping CREs and
other-type max CPM >= 4x granule CPM), granule_on (granule CPM above the median), and the rest.
Effects use the ratio-of-pooled-sums estimator of claim2_activity.py.
"""
from pathlib import Path

import numpy as np
import pandas as pd

S = Path("/data2/codex/work/scratch/opus/redteam")
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
LV = Path("/data2/codex/work/retained/lineage")
CRE = "/data2/codex/research/investigations/lineage/results/cre_coordinates.tsv.gz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
NONREC = ["Interneuron_late", "Microglia", "OPC", "Oligodendrocyte", "PC", "Vascular", "astro_Bergmann", "astro_parenhymal"]


def main():
    z = pd.read_csv(LV / "samples.tsv", sep="\t")
    n = 261642
    k = np.memmap(LV / "counts.i4", mode="r", dtype="<i4", shape=(len(z), n))
    p63 = z[z.Dev_stage == "P63"]

    def cpm(types):
        idx = p63.index[p63.Cell_type.isin(types)]
        tot = z.loc[idx, "access_counts"].sum()
        return np.asarray(k[idx].sum(axis=0), dtype=np.float64) * 1e6 / tot

    gran = cpm(["GC_mature_P63"])
    other = np.max(np.vstack([cpm([t]) for t in NONREC]), axis=0)
    cre = pd.read_csv(CRE, sep="\t", usecols=["chrom", "start", "end", "order"])
    cre["gran"] = gran[cre.order.to_numpy()]
    cre["other"] = other[cre.order.to_numpy()]
    el = pd.read_csv(OUT / "claim2_elements.tsv.gz", sep="\t", index_col=0)
    g_el = pd.Series(np.nan, index=el.index)
    o_el = pd.Series(np.nan, index=el.index)
    for c, g in el.groupby("chrom"):
        cc = cre[cre.chrom == c].sort_values("start")
        cs, ce = cc.start.to_numpy(), cc.end.to_numpy()
        cg, co = cc.gran.to_numpy(), cc.other.to_numpy()
        for i, s, e in zip(g.index, g.start, g.end):
            j = np.searchsorted(cs, e)
            lo = max(0, j - 60)
            hit = ce[lo:j] > s
            if hit.any():
                g_el[i] = cg[lo:j][hit].max()
                o_el[i] = co[lo:j][hit].max()
    el["gran_cpm"], el["other_cpm"] = g_el, o_el
    has = el.gran_cpm.notna()
    q25, q50 = el.loc[has, "gran_cpm"].quantile([0.25, 0.5])
    grp = pd.Series("no_cre", index=el.index)
    grp[has] = "intermediate"
    grp[has & (el.gran_cpm < q25) & (el.other_cpm >= 4 * el.gran_cpm.clip(lower=1e-3))] = "granule_off_other_on"
    grp[has & (el.gran_cpm > q50)] = "granule_on"
    el["access_group"] = grp
    print("groups", grp.value_counts().to_dict(), "granule CPM q25/q50", round(q25, 2), round(q50, 2))

    # effects (reuse claim2_activity estimator)
    m = pd.read_csv(META, sep="\t", dtype=str)
    m = m[m.run_accession.isin([p.name[5:-7] for p in S.glob("counts/elem_*.tsv.gz")])]
    m["mark"] = m.public_name.str.extract(r"^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3)")[0]
    m["genotype"] = np.where(m.public_name.str.contains("Mut"), "mut", "ctrl")
    m = m.rename(columns={"run_accession": "srr", "collection_date": "date"})
    E = {s: pd.read_csv(S / f"counts/elem_{s}.tsv.gz", sep="\t").set_index("id") for s in m.srr}
    for s in E:
        E[s]["body"] = E[s][["body_sub", "body_mono", "body_di"]].sum(axis=1)
        E[s]["ring"] = E[s][["ring_sub", "ring_mono", "ring_di"]].sum(axis=1)
    T = {s: pd.read_csv(S / f"counts/tot_{s}.tsv", sep="\t").readable_total.iloc[0] for s in m.srr}

    def eff(mark, ids, col):
        v = {}
        for d, g in m[m.mark == mark].groupby("date"):
            if set(g.genotype) != {"mut", "ctrl"}:
                continue
            r = {gt: sum(E[s].loc[ids, col].sum() for s in g[g.genotype == gt].srr) / sum(T[s] for s in g[g.genotype == gt].srr)
                 for gt in ("mut", "ctrl")}
            v[d] = np.log2(r["mut"] / r["ctrl"])
        return v

    el["acq"] = pd.qcut(el.ac_density, 5, labels=False)
    rows = []
    for gname in ["granule_on", "intermediate", "granule_off_other_on", "no_cre"]:
        for q in range(5):
            ids = el.index[(el.access_group == gname) & (el.acq == q)]
            if len(ids) < 25:
                continue
            r = {"group": gname, "ac_density_quintile": q + 1, "n": len(ids),
                 "median_gran_cpm": el.loc[ids, "gran_cpm"].median(), "median_other_cpm": el.loc[ids, "other_cpm"].median()}
            for mark, key in [("H2AK119ubLate", "ub"), ("H3K27acLate", "ac"), ("H3K27me1Late", "me1")]:
                for col in ["body", "ring"]:
                    v = eff(mark, ids, col)
                    r[f"{key}_{col}"] = np.mean(list(v.values()))
                    if key == "ub" and col == "body":
                        r["ub_body_min"], r["ub_body_max"] = min(v.values()), max(v.values())
            rows.append(r)
    R = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(R.round(3).to_string(index=False))
    R.to_csv(OUT / "claim2_granule_access.tsv", sep="\t", index=False)
    el.to_csv(OUT / "claim2_elements_access.tsv.gz", sep="\t")


if __name__ == "__main__":
    main()
