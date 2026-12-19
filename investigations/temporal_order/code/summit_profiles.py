# research/investigations/temporal_order/code/summit_profiles.py
"""Fragment-length-resolved profiles of adult H2AK119ub and H3K27ac fragments around control ATAC
summits (ATAC_ctrl.bed interval centers; distal and all), by genotype and collection date.

Purpose: distinguish nucleosomal H2AK119ub on elements' flanking nucleosomes from non-specific
pA-MNase cutting of nucleosome-free DNA (short fragments centred on the accessible site).
Signal = fragment midpoints per 25 bp bin within ±3 kb, per million readable fragments.
Length classes: <120 bp (subnucleosomal), 120-250 (mononucleosomal), >250.
Sites are split by control H3K27ac level tertile (from adult ac libraries counts at overlapping
K27ac_ctrl peaks would need a join; here we use ATAC peak width-independent centers and report all).
"""
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path

R = Path("/data2/codex/research/investigations/temporal_order/results")
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
ATAC = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/ATAC_ctrl.bed"
CHROMS = [f"chr{i}" for i in range(1, 20)]
W, B = 3000, 25
NB = 2 * W // B
LENS = [(0, 120, "sub"), (120, 250, "mono"), (250, 2000, "long")]


def main():
    L = pd.read_csv(R / "libraries.tsv", sep="\t", dtype={"date": str})
    L = L[L.age == "adult"]
    at = pd.read_csv(ATAC, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    at = at[at.chrom.isin(CHROMS)]
    at["c"] = (at.start + at.end) // 2
    z = np.load(LAB)
    lab = {c: z[f"lab_{c}"] for c in CHROMS}
    # class of the summit bin (active vs other) for reporting
    at["cls"] = [int(lab[c][min(p // 50, lab[c].size - 1)]) for c, p in zip(at.chrom, at.c)]
    centers = {c: np.sort(at[at.chrom == c].c.to_numpy()) for c in CHROMS}
    rows = []
    for _, r in L.iterrows():
        t = pq.read_table(r.path, columns=["ch", "left", "span", "mapq"]).to_pandas()
        t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
        prof = {k: np.zeros(NB) for _, _, k in LENS}
        for ch, sub in t.groupby("ch"):
            chrom = f"chr{int(ch)}"
            mid = sub.left.to_numpy(np.int64) + sub.span.to_numpy(np.int64) // 2
            span = sub.span.to_numpy(np.int64)
            cen = centers[chrom]
            # nearest center for each fragment
            i = np.searchsorted(cen, mid)
            i0 = np.clip(i - 1, 0, len(cen) - 1)
            i1 = np.clip(i, 0, len(cen) - 1)
            d0 = mid - cen[i0]
            d1 = mid - cen[i1]
            d = np.where(np.abs(d0) <= np.abs(d1), d0, d1)
            ok = np.abs(d) < W
            for lo, hi, k in LENS:
                m = ok & (span >= lo) & (span < hi)
                prof[k] += np.bincount(((d[m] + W) // B).astype(np.int64), minlength=NB)[:NB]
        for _, _, k in LENS:
            for j in range(NB):
                rows.append({"name": r["name"], "mark": r.mark, "genotype": r.genotype, "date": r.date,
                             "len": k, "pos": -W + j * B + B // 2, "per_M_readable": prof[k][j] / r.readable_total * 1e6})
    D = pd.DataFrame(rows)
    D.to_csv(R / "summit_profiles.tsv.gz", sep="\t", index=False)
    # summary: center (|pos|<150) vs nucleosomal flank (150-1000) vs far (2000-3000) by genotype
    def zone(p):
        a = abs(p)
        return "center" if a < 150 else ("flank" if a < 1000 else ("mid" if a < 2000 else "far"))
    D["zone"] = D.pos.map(zone)
    S = D.groupby(["mark", "len", "zone", "name", "genotype", "date"]).per_M_readable.sum().reset_index()
    out = []
    for (mark, ln, zn), g in S.groupby(["mark", "len", "zone"]):
        vals = []
        for d, gg in g.groupby("date"):
            if set(gg.genotype) != {"ctrl", "mut"}:
                continue
            vals.append(np.log2(gg[gg.genotype == "mut"].per_M_readable.mean()) - np.log2(gg[gg.genotype == "ctrl"].per_M_readable.mean()))
        out.append({"mark": mark, "len": ln, "zone": zn, "log2_mut_ctrl_mean": np.mean(vals), "min": np.min(vals), "max": np.max(vals), "n_dates": len(vals),
                    "ctrl_per_M": g[g.genotype == "ctrl"].per_M_readable.mean(), "mut_per_M": g[g.genotype == "mut"].per_M_readable.mean()})
    O = pd.DataFrame(out)
    O.to_csv(R / "summit_zone_effects.tsv", sep="\t", index=False)
    print(O.round(3).to_string(index=False))
    print("ATAC summits:", len(at), "by class:", at.cls.value_counts().to_dict())


if __name__ == "__main__":
    main()
