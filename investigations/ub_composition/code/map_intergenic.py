# research/investigations/ub_composition/code/map_intergenic.py
"""Rebuild the 1 Mb quiet-chromatin map from intergenic quiet bins only (class quiet_inter), and separately
from quiet gene bodies (quiet_genic), for H2AK119ub, H3K27me1 and H3K27ac. Excludes the Cre artifact regions.
Per date: log2(mutant share / control share) per megabase, centred on that date's class-wide shift.
Then: date reproducibility, cross-mark correlation and the adult RNA slope with the full covariate set."""
import itertools
import numpy as np, pandas as pd, pyarrow.parquet as pq
import statsmodels.formula.api as smf
from scipy.stats import pearsonr
LAB = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
META = pd.read_csv("/data2/codex/research/investigations/fragments/results/public_metadata.tsv", sep="\t", dtype=str)
CH = [f"chr{i}" for i in range(1, 20)]; BIN = 50; MB = 1_000_000 // BIN
CRE = [("chr6", 64725000, 64735000), ("chr8", 49660000, 49835000), ("chr8", 30000000, 43000000)]
z = np.load(LAB)
lab = {}
for c in CH:
    l = z[f"lab_{c}"].copy()
    for cc, s, e in CRE:
        if cc == c:
            l[s // BIN:e // BIN + 1] = 7
    lab[c] = l
def counts(srr):
    t = pq.read_table(f"/data2/codex/work/retained/fragments/{srr}.parquet", columns=["ch", "left", "span", "mapq"]).to_pandas()
    t = t[t.mapq >= 30].drop_duplicates(["ch", "left", "span"])
    rows = []; readable = 0
    for ch, s in t.groupby("ch"):
        c = f"chr{int(ch)}"; b = np.minimum((s.left.to_numpy(np.int64) + s.span.to_numpy(np.int64) // 2) // BIN, lab[c].size - 1)
        L = lab[c][b]; readable += int((L < 7).sum())
        for cls, code in [("inter", 0), ("genic", 1)]:
            mb = np.bincount(b[L == code] // MB, minlength=lab[c].size // MB + 1)
            for k, v in enumerate(mb):
                rows.append((c, k, cls, int(v)))
    df = pd.DataFrame(rows, columns=["chrom", "mb", "cls", "n"]); df["readable"] = readable
    return df
# territory per megabase per class
terr = []
for c in CH:
    for cls, code in [("inter", 0), ("genic", 1)]:
        tb = np.bincount(np.nonzero(lab[c] == code)[0] // MB, minlength=lab[c].size // MB + 1)
        terr += [(c, k, cls, int(v) * BIN) for k, v in enumerate(tb)]
T = pd.DataFrame(terr, columns=["chrom", "mb", "cls", "bp"])
maps = []
for prefix, mark in [("H2AK119ubLate", "ub"), ("H3K27me1Late", "me1"), ("H3K27acLate", "ac")]:
    m = META[META.public_name.str.startswith(prefix)]
    per = {r.public_name: counts(r.run_accession) for _, r in m.iterrows()}
    for d, s in m.groupby("collection_date"):
        g = {n: ("mut" if "Mut" in n else "ctrl") for n in s.public_name}
        if set(g.values()) != {"ctrl", "mut"}:
            continue
        for cls in ["inter", "genic"]:
            def pooled(geno):
                xs = [per[n][per[n].cls == cls].set_index(["chrom", "mb"]).n / per[n].readable.iloc[0] for n in g if g[n] == geno]
                return sum(xs) / len(xs)
            mu, ct = pooled("mut"), pooled("ctrl")
            lr = np.log2((mu + 1e-7) / (ct + 1e-7))
            tt = T[T.cls == cls].set_index(["chrom", "mb"]).bp
            ok = tt.reindex(lr.index) >= 200000
            lr = lr[ok]; lr = lr - np.log2(mu[ok].sum() / ct[ok].sum())
            maps.append(lr.rename("lr").reset_index().assign(mark=mark, date=d, cls=cls))
    print(mark, "done", flush=True)
Mp = pd.concat(maps); Mp.to_csv("/data2/codex/research/investigations/ub_composition/results/map_intergenic_by_date.tsv.gz", sep="\t", index=False)
out = []
for (mark, cls), s in Mp.groupby(["mark", "cls"]):
    W = s.pivot_table(index=["chrom", "mb"], columns="date", values="lr").dropna()
    rs = [pearsonr(W[a], W[b])[0] for a, b in itertools.combinations(W.columns, 2)]
    out.append({"mark": mark, "cls": cls, "n_mb": len(W), "between_date_r_min": min(rs), "between_date_r_max": max(rs)})
print(pd.DataFrame(out).round(3).to_string(index=False))
mean = Mp.groupby(["mark", "cls", "chrom", "mb"]).lr.mean().unstack(["mark", "cls"])
for cls in ["inter", "genic"]:
    x = mean[[("ub", cls), ("me1", cls), ("ac", cls)]].dropna()
    print(cls, "ub vs me1 r", round(pearsonr(x[("ub", cls)], x[("me1", cls)])[0], 3), "ub vs ac r", round(pearsonr(x[("ub", cls)], x[("ac", cls)])[0], 3), "n", len(x))
both = mean[[("ub", "inter"), ("ub", "genic")]].dropna()
print("ub intergenic vs genic map r", round(pearsonr(both.iloc[:, 0], both.iloc[:, 1])[0], 3), "n", len(both))
# RNA slope with the intergenic-only map
G = pd.read_csv("/data2/codex/research/investigations/rna/tables/salmon_adult_adjusted_genes.tsv", sep="\t")
G = G[G.in_model & G.log2FoldChange.notna() & G.chrom.isin(CH)].copy()
G["mb"] = ((G.start + G.end) // 2) // 1_000_000; G["loglen"] = np.log10(G.end - G.start); G["logbm"] = np.log2(G.baseMean + 1)
pc = pd.read_parquet("/data2/codex/work/retained/contacts/pc1_bins.parquet", columns=["chrom", "start", "adult_ctrl", "adult_change"])
pc["mb"] = pc.start // 1_000_000; pc = pc.groupby(["chrom", "mb"])[["adult_ctrl", "adult_change"]].mean().reset_index()
def per_mb(path, name):
    b = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"]); b["mb"] = ((b.s + b.e) // 2) // 1_000_000
    return b.groupby(["chrom", "mb"]).size().rename(name).reset_index()
ac = per_mb("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed", "n_ac")
up = per_mb("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed", "n_ubup")
res = []
for cls in ["inter", "genic"]:
    mp = mean[("ub", cls)].rename("ub_map").reset_index()
    D = G.merge(mp, on=["chrom", "mb"]).merge(pc, on=["chrom", "mb"], how="left").merge(ac, on=["chrom", "mb"], how="left").merge(up, on=["chrom", "mb"], how="left")
    D[["n_ac", "n_ubup"]] = D[["n_ac", "n_ubup"]].fillna(0); D = D.dropna(subset=["adult_ctrl", "ub_map"])
    for f in ["log2FoldChange ~ ub_map + loglen + logbm", "log2FoldChange ~ ub_map + loglen + logbm + np.log1p(n_ac) + np.log1p(n_ubup) + adult_ctrl + adult_change + C(chrom)"]:
        fit = smf.ols(f, D).fit(cov_type="cluster", cov_kwds={"groups": D.chrom})
        res.append({"map": cls, "model": "basic" if "n_ac" not in f else "full", "n": int(fit.nobs), "coef": fit.params["ub_map"], "se": fit.bse["ub_map"]})
R = pd.DataFrame(res); print(R.round(4).to_string(index=False))
R.to_csv("/data2/codex/research/investigations/ub_composition/results/map_intergenic_rna.tsv", sep="\t", index=False)
