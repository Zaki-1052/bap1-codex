# research/reviews/opus_audit/crossmark_diffbind/code/pca_and_filter.py
# (1) S7A/S7C check: the lab script calls dba.plotPCA(dbAnalyze, contrast = 1), which uses only
#     FDR <= 0.05 sites, so genotype separation is guaranteed by selection. Recompute PCA on all
#     tested sites (log2 full-library CPM) and on the lab-significant sites only.
# (2) Default-filter check: are the 152 canonical, non-blacklisted H3K27ac peaks missing from the
#     lab's K27me3_inK27ac table the lowest-count peaks for H3K27me3?
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import bioframe as bf

HERE = Path(__file__).resolve().parents[1]
RES = HERE / "results"
DPA = Path("/data2/rs_256/workdir/DPA")
AUTOS = [f"chr{i}" for i in range(1, 20)]
ANALYSES = {
    "K27me3_inK27ac": ("H3K27me3", "inK27ac", "in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt"),
    "K27ac_inK27me3": ("H3K27ac", "inK27me3", "in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt"),
    "ATAC_inK27ac": ("ATAC", "inK27ac", "in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt"),
    "ATAC_inK27me3": ("ATAC", "inK27me3", "in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt"),
}


def pca(mat: np.ndarray, n=3):
    x = mat - mat.mean(axis=1, keepdims=True)
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    var = s ** 2 / (s ** 2).sum()
    return vt[:n].T * s[:n], var[:n]


def main():
    lib = pd.read_csv(RES / "library_sizes.tsv", sep="\t")
    rows = []
    for name, (mark, ps, tab) in ANALYSES.items():
        lab = pd.read_csv(DPA / tab, sep="\t")
        lab["peak_id"] = lab.seqnames + ":" + lab.start.astype(str) + "-" + lab.end.astype(str)
        lab = lab[lab.seqnames.isin(AUTOS)]
        c = pd.read_csv(RES / f"counts_{ps}.tsv.gz", sep="\t").set_index("peak_id").loc[lab.peak_id]
        L = lib[lib["mark"] == mark]
        y = c[L["sample"].tolist()].to_numpy(float)
        cpm = np.log2((y + 0.5) / L.frag_autosomal_q15.to_numpy()[None, :] * 1e6)
        geno = L.genotype.to_numpy()
        for subset, keep in (("all_tested", np.ones(len(lab), bool)), ("lab_FDR05_only", (lab.FDR < 0.05).to_numpy())):
            sc, var = pca(cpm[keep])
            for k in range(2):
                pc = sc[:, k]
                sep = (pc[geno == "mut"].min() > pc[geno == "ctrl"].max()) or (pc[geno == "mut"].max() < pc[geno == "ctrl"].min())
                # correlation of PC with genotype and with collection date
                g = (geno == "mut").astype(float)
                r_g = abs(np.corrcoef(pc, g)[0, 1])
                dates = pd.get_dummies(L.date).to_numpy(float)
                beta, *_ = np.linalg.lstsq(np.c_[np.ones(len(pc)), dates[:, 1:]], pc, rcond=None)
                fitted = np.c_[np.ones(len(pc)), dates[:, 1:]] @ beta
                r2_date = 1 - ((pc - fitted) ** 2).sum() / ((pc - pc.mean()) ** 2).sum()
                rows.append(dict(analysis=name, subset=subset, n_sites=int(keep.sum()), pc=k + 1,
                                 var_explained=round(float(var[k]), 3), genotype_perfectly_separated=bool(sep),
                                 abs_r_genotype=round(float(r_g), 3), r2_collection_date=round(float(r2_date), 3)))
    out = pd.DataFrame(rows)
    out.to_csv(RES / "pca_check.tsv", sep="\t", index=False)
    print(out.to_string(index=False))

    # (2) filter check for K27me3_inK27ac
    lab = pd.read_csv(DPA / ANALYSES["K27me3_inK27ac"][2], sep="\t")
    keys = set(lab.seqnames + ":" + lab.start.astype(str) + "-" + lab.end.astype(str))
    bl = pd.read_csv(RES / "mm10_blacklist_greylistchip.bed", sep="\t", header=None, names=["chrom", "start", "end"])
    bl["start"] -= 1
    c = pd.read_csv(RES / "counts_inK27ac.tsv.gz", sep="\t")
    q = c[["chrom", "start", "end"]].copy(); q["start"] -= 1
    c["blacklisted"] = bf.count_overlaps(q, bl)["count"].to_numpy() > 0
    me3 = lib[lib["mark"] == "H3K27me3"]["sample"].tolist()
    c["max_me3"] = c[me3].max(axis=1)
    c["in_lab"] = c.peak_id.isin(keys)
    c["w"] = c.end - c.start + 1
    c["max_me3_per_kb"] = c.max_me3 / c.w * 1000
    nb = c[~c.blacklisted]
    print("\nK27me3_inK27ac filter check (autosomal, not blacklisted):")
    print(nb.groupby("in_lab")[["max_me3", "max_me3_per_kb", "w"]].describe(percentiles=[.05, .5, .95]).T.to_string())
    # rank of dropped peaks by max count
    nb = nb.assign(rank_max=nb.max_me3.rank(method="average") / len(nb))
    d = nb[~nb.in_lab]
    print(f"dropped n={len(d)}; their max-count rank quantile: median {d.rank_max.median():.3f}, 95th {d.rank_max.quantile(.95):.3f}")
    thr = d.max_me3.max()
    print(f"largest max H3K27me3 count among dropped: {thr}; kept peaks with max <= that: {(nb.in_lab & (nb.max_me3 <= thr)).sum()}")
    nb[["peak_id", "w", "max_me3", "in_lab"]].to_csv(RES / "K27me3_inK27ac_filter_check.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    sys.exit(main())
