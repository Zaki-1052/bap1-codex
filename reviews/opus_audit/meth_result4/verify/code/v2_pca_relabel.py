# research/reviews/opus_audit/meth_result4/verify/code/v2_pca_relabel.py
# Independent re-implementation of section_85 PCA (row-mean NA imputation,
# drop near-zero variance rows, prcomp(center, scale)) on the lab regional-frac
# extracts, with all chromosomes / autosomes / chrX only, and an exact
# 35-split balanced relabeling on the same extract fractions (features restricted
# to the rows tested in the archived DMR BED, i.e. passing the depth rule).
import sys, datetime, itertools, glob
import numpy as np, pandas as pd

print("start", datetime.datetime.utcnow().isoformat(), "UTC", " ".join(sys.argv))
BASE = "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality"
RES = f"{BASE}/outputs/run-5/outputs_CG/Results"
OUT = "/data2/codex/research/reviews/opus_audit/meth_result4/verify/results"
meta = pd.read_csv(f"{BASE}/metadata.tsv", sep="\t")
EXTRACT = {
    "genes": "gencode.vM25.mouse.genes.annotation/Extract_20260402_190326",
    "shores": "gencode.vM25.mouse.cpg_shores.annotation/Extract_20260402_190138",
    "shelves": "gencode.vM25.mouse.cpg_shelves.annotation/Extract_20260402_185949",
    "promoters": "gencode.vM25.mouse.promoters.annotation/Extract_20260402_190513",
    "islands": "gencode.vM25.mouse.cpg_islands.annotation/Extract_20260402_185802",
    "tss": "gencode.vM25.mouse.tss_region.annotation/Extract_20260402_190700",
}
DMR = {
    "genes": "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818",
    "shores": "gencode.vM25.mouse.cpg_shores.annotation/DMR_20260402_191531",
    "shelves": "gencode.vM25.mouse.cpg_shelves.annotation/DMR_20260402_191227",
    "promoters": "gencode.vM25.mouse.promoters.annotation/DMR_20260402_192045",
    "islands": "gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_191006",
    "tss": "gencode.vM25.mouse.tss_region.annotation/DMR_20260402_192302",
}
AUTO = [str(i) for i in range(1, 20)]


def read_extract(ctx, mark):
    f = glob.glob(f"{RES}/{EXTRACT[ctx]}/Extract_{mark}_regional-frac_*.tsv.gz")
    assert len(f) == 1, f
    df = pd.read_csv(f[0], sep="\t", dtype={"Chromosome": str})
    cols = [c for c in df.columns if c.endswith(f"_num_{mark}_region_frac")]
    assert len(cols) == 8
    ids = [c.replace(f"_num_{mark}_region_frac", "") for c in cols]
    m = meta.set_index("sample_id").loc[ids].reset_index()
    return df, cols, m


def lab_pca(df, cols):
    mat = df[cols].to_numpy(float)
    # row-mean imputation, as section 85
    rm = np.nanmean(np.where(np.isnan(mat), np.nan, mat), axis=1)
    for i in np.where(np.isnan(mat).any(1) & ~np.isnan(mat).all(1))[0]:
        mat[i, np.isnan(mat[i])] = rm[i]
    v = np.nanvar(mat, axis=1, ddof=1)
    keep = ~np.isnan(v) & (v > 1e-10)
    X = mat[keep].T  # samples x features
    X = (X - X.mean(0)) / X.std(0, ddof=1)
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    ve = S ** 2 / (S ** 2).sum() * 100
    scores = U * S
    return ve, scores, keep.sum(), Vt


rows = []
for mark in ["mc", "hmc"]:
    df, cols, m = read_extract("genes", mark)
    g = (m.condition == "mutant").astype(float).values
    s = (m.sex == "male").astype(float).values
    b = (m.batch == 2).astype(float).values
    for label, sel in [("all", np.ones(len(df), bool)), ("autosomes", df.Chromosome.isin(AUTO).values),
                       ("chrX", (df.Chromosome == "X").values)]:
        ve, sc, n, Vt = lab_pca(df[sel], cols)
        r = dict(mark=mark, subset=label, n_features=int(n), PC1=round(ve[0], 2), PC2=round(ve[1], 2), PC3=round(ve[2], 2))
        for k in range(3):
            r[f"PC{k+1}_r_geno"] = round(np.corrcoef(sc[:, k], g)[0, 1], 2)
            r[f"PC{k+1}_r_sex"] = round(np.corrcoef(sc[:, k], s)[0, 1], 2)
            r[f"PC{k+1}_r_batch"] = round(np.corrcoef(sc[:, k], b)[0, 1], 2)
        if label == "all":
            # share of PC2 squared loading on chrX rows
            kept = df[sel].copy()
            mat = kept[cols].to_numpy(float)
            v = np.nanvar(mat, axis=1, ddof=1)
            # recompute keep mask consistent with lab_pca (after imputation var unchanged in nan rows)
            chrx = kept.Chromosome.values == "X"
            # lab_pca dropped rows; rebuild with same rule
            mat2 = mat.copy()
            rm = np.nanmean(mat2, axis=1)
            for i in np.where(np.isnan(mat2).any(1) & ~np.isnan(mat2).all(1))[0]:
                mat2[i, np.isnan(mat2[i])] = rm[i]
            vv = np.nanvar(mat2, axis=1, ddof=1)
            kk = ~np.isnan(vv) & (vv > 1e-10)
            load2 = Vt[1] ** 2
            r["chrX_share_PC2_sqload"] = round(100 * load2[chrx[kk]].sum() / load2.sum(), 1)
            r["chrX_feature_share"] = round(100 * chrx[kk].mean(), 1)
        rows.append(r)
pca = pd.DataFrame(rows)
pca.to_csv(f"{OUT}/v2_pca.tsv", sep="\t", index=False)
print(pca.to_string())

# ---- 35 balanced splits ------------------------------------------------------
splits = []
for comb in itertools.combinations(range(8), 4):
    if 0 in comb:  # each split once (group containing pool 0)
        splits.append(np.array(comb))
assert len(splits) == 35


def split_label(idx, m):
    a = np.zeros(8, bool)
    a[idx] = True
    names = []
    for nm, v in [("genotype", m.condition == "mutant"), ("sex", m.sex == "male"), ("batch", m.batch == 2)]:
        v = v.values
        if (a == v).all() or (a == ~v).all():
            names.append(nm)
    return names[0] if names else ""


rel = []
for ctx in EXTRACT:
    for mark in ["mc", "hmc"]:
        df, cols, m = read_extract(ctx, mark)
        dmr_f = glob.glob(f"{RES}/{DMR[ctx]}/DMR_{mark}_control__mutant_*.bed")[0]
        tested = pd.read_csv(dmr_f, sep="\t", dtype={"Chromosome": str})[["Chromosome", "Start", "End"]].drop_duplicates()
        df = df.merge(tested.assign(t=1), on=["Chromosome", "Start", "End"], how="inner").drop_duplicates(["Chromosome", "Start", "End"])
        for region, sel in [("autosomes", df.Chromosome.isin(AUTO)), ("chrX", df.Chromosome == "X")]:
            X = 100 * df.loc[sel, cols].to_numpy(float)
            X = X[~np.isnan(X).any(1)]
            # remove per-pool genome-wide median offset as a sensitivity
            Xc = X - np.median(X, axis=0, keepdims=True)
            stats = []
            for idx in splits:
                a = np.zeros(8, bool); a[idx] = True
                d = X[:, a].mean(1) - X[:, ~a].mean(1)
                dc = Xc[:, a].mean(1) - Xc[:, ~a].mean(1)
                stats.append((split_label(idx, m), np.mean(d ** 2), np.mean(dc ** 2), np.mean(np.abs(d) >= 2)))
            st = pd.DataFrame(stats, columns=["label", "msq", "msq_centered", "frac_ge2"])
            for stat in ["msq", "msq_centered", "frac_ge2"]:
                rk = st[stat].rank(ascending=False, method="min")
                for nm in ["genotype", "sex", "batch"]:
                    rel.append(dict(context=ctx, mark=mark, region=region, n=len(X), stat=stat, factor=nm,
                                    rank=int(rk[st.label == nm].iloc[0]),
                                    value=round(float(st.loc[st.label == nm, stat].iloc[0]), 4),
                                    median_other=round(float(st.loc[st.label == "", stat].median()), 4)))
rel = pd.DataFrame(rel)
rel.to_csv(f"{OUT}/v2_relabel35.tsv", sep="\t", index=False)
piv = rel.groupby(["region", "factor"])["rank"].agg(["min", "max"])
print(piv.to_string())
print(rel[(rel.stat == "msq")].pivot_table(index=["context", "mark"], columns=["region", "factor"], values="rank").to_string())
# rms example: genes mc
ex = rel[(rel.context == "genes") & (rel.mark == "mc") & (rel.stat == "msq")]
print("genes mc rms contrast (pp):", {f"{r.region}:{r.factor}": round(np.sqrt(r.value), 2) for r in ex.itertuples()},
      "median null rms", {r.region: round(np.sqrt(r.median_other), 2) for r in ex.itertuples()})
print("end", datetime.datetime.utcnow().isoformat(), "UTC")
