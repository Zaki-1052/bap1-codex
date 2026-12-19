# research/reviews/opus_redteam/code/claim2_granule_share.py
"""Claim 2, abundance-weighted cell-autonomy check. For each control H3K27ac element, the share of raw P63
atlas accessibility counts (all P63 pseudobulks, summed over overlapping CREs) that come from mature granule
nuclei. Because granule nuclei dominate the P63 atlas (and the bulk tissue), this approximates the fraction of
the element's bulk accessible chromatin contributed by the Bap1-deleted lineage. If the H2AK119ub share gain
requires activity in deleted cells, elements with a low granule share should not gain in proportion to bulk
H3K27ac. Effects use the ratio-of-pooled-sums estimator (claim2_activity.py)."""
from pathlib import Path

import numpy as np
import pandas as pd

S = Path("/data2/codex/work/scratch/opus/redteam")
OUT = Path("/data2/codex/research/reviews/opus_redteam/results")
LV = Path("/data2/codex/work/retained/lineage")
CRE = "/data2/codex/research/investigations/lineage/results/cre_coordinates.tsv.gz"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"


def main():
    z = pd.read_csv(LV / "samples.tsv", sep="\t")
    k = np.memmap(LV / "counts.i4", mode="r", dtype="<i4", shape=(len(z), 261642))
    p63 = z[z.Dev_stage == "P63"]
    gi = p63.index[p63.Cell_type == "GC_mature_P63"]
    tot = np.asarray(k[p63.index].sum(axis=0), dtype=np.float64)
    gra = np.asarray(k[gi].sum(axis=0), dtype=np.float64)
    print("P63 nuclei: granule", int(p63.loc[gi, "n"].sum()), "of", int(p63.n.sum()),
          "; granule share of P63 accessibility counts", round(gra.sum() / tot.sum(), 3))
    cre = pd.read_csv(CRE, sep="\t", usecols=["chrom", "start", "end", "order"])
    cre["g"] = gra[cre.order.to_numpy()]
    cre["t"] = tot[cre.order.to_numpy()]
    el = pd.read_csv(OUT / "claim2_elements.tsv.gz", sep="\t", index_col=0)
    gs = pd.Series(np.nan, index=el.index)
    tt = pd.Series(np.nan, index=el.index)
    for c, g in el.groupby("chrom"):
        cc = cre[cre.chrom == c].sort_values("start")
        cs, ce, cg, ct = cc.start.to_numpy(), cc.end.to_numpy(), cc.g.to_numpy(), cc.t.to_numpy()
        for i, s, e in zip(g.index, g.start, g.end):
            j = np.searchsorted(cs, e)
            lo = max(0, j - 60)
            hit = ce[lo:j] > s
            if hit.any() and ct[lo:j][hit].sum() > 0:
                gs[i] = cg[lo:j][hit].sum() / ct[lo:j][hit].sum()
                tt[i] = ct[lo:j][hit].sum()
    el["granule_share"], el["p63_counts"] = gs, tt
    print("granule share among elements with a CRE:", el.granule_share.describe().round(3).to_dict())
    for t in [0.3, 0.5, 0.7]:
        print(f"  elements with granule share < {t}: {(el.granule_share < t).sum()}")
    m = pd.read_csv(META, sep="\t", dtype=str)
    m = m[m.public_name.str.startswith(("H2AK119ubLate", "H3K27acLate"))]
    m["mark"] = np.where(m.public_name.str.startswith("H2AK119ub"), "ub", "ac")
    m["genotype"] = np.where(m.public_name.str.contains("Mut"), "mut", "ctrl")
    E = {s: pd.read_csv(S / f"counts/elem_{s}.tsv.gz", sep="\t").set_index("id") for s in m.run_accession}
    for s in E:
        E[s]["body"] = E[s][["body_sub", "body_mono", "body_di"]].sum(axis=1)
        E[s]["ring"] = E[s][["ring_sub", "ring_mono", "ring_di"]].sum(axis=1)
    T = {s: pd.read_csv(S / f"counts/tot_{s}.tsv", sep="\t").readable_total.iloc[0] for s in m.run_accession}

    def eff(mark, ids, col):
        v = []
        for d, g in m[m.mark == mark].groupby("collection_date"):
            if set(g.genotype) != {"mut", "ctrl"}:
                continue
            r = {gt: sum(E[s].loc[ids, col].sum() for s in g[g.genotype == gt].run_accession) /
                 sum(T[s] for s in g[g.genotype == gt].run_accession) for gt in ("mut", "ctrl")}
            v.append(np.log2(r["mut"] / r["ctrl"]))
        return np.mean(v), min(v), max(v)

    el["share_band"] = pd.cut(el.granule_share, [-0.01, 0.5, 0.7, 0.85, 1.01], labels=["<0.5", "0.5-0.7", "0.7-0.85", ">=0.85"])
    el["acq"] = pd.qcut(el.ac_density, 5, labels=False)
    rows = []
    for b in ["<0.5", "0.5-0.7", "0.7-0.85", ">=0.85"]:
        for q in range(5):
            ids = el.index[(el.share_band == b) & (el.acq == q)]
            if len(ids) < 20:
                continue
            ub = eff("ub", ids, "body"); ubr = eff("ub", ids, "ring"); ac = eff("ac", ids, "body")
            rows.append({"granule_share": b, "ac_density_quintile": q + 1, "n": len(ids),
                         "ub_body": ub[0], "ub_body_min_date": ub[1], "ub_body_max_date": ub[2], "ub_ring": ubr[0], "ac_body": ac[0]})
    R = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    print(R.round(3).to_string(index=False))
    R.to_csv(OUT / "claim2_granule_share.tsv", sep="\t", index=False)
    el[["granule_share", "p63_counts", "share_band"]].to_csv(OUT / "claim2_element_granule_share.tsv.gz", sep="\t")


if __name__ == "__main__":
    main()
