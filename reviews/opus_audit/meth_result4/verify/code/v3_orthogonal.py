# research/reviews/opus_audit/meth_result4/verify/code/v3_orthogonal.py
# The seven orthogonal contrasts of the balanced 2x2x2 pool design (G, S, B and
# the four interactions), computed from the lab regional-frac extracts on rows
# tested in the archived DMR BEDs. Under exchangeable pool noise the four
# interactions and a null main effect share one sampling distribution, so the
# rank of S among {S, GxS, GxB, BxS, GxBxS} is the honest exact-permutation-style
# comparison (uniform on 1..5 under the null). Also reports where S falls among
# the 18 balanced splits that are orthogonal to genotype.
import sys, datetime, itertools, glob
import numpy as np, pandas as pd

print("start", datetime.datetime.utcnow().isoformat(), "UTC", " ".join(sys.argv))
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/meth_result4/verify/code")
from v2_pca_relabel import read_extract, EXTRACT, DMR, RES, AUTO, OUT  # noqa: E402 (re-runs v2 prints; harmless)

rows = []
for ctx in EXTRACT:
    for mark in ["mc", "hmc"]:
        df, cols, m = read_extract(ctx, mark)
        dmr_f = glob.glob(f"{RES}/{DMR[ctx]}/DMR_{mark}_control__mutant_*.bed")[0]
        tested = pd.read_csv(dmr_f, sep="\t", dtype={"Chromosome": str})[["Chromosome", "Start", "End"]].drop_duplicates()
        df = df.merge(tested, on=["Chromosome", "Start", "End"], how="inner").drop_duplicates(["Chromosome", "Start", "End"])
        G = np.where(m.condition == "mutant", 1, -1)
        S = np.where(m.sex == "male", 1, -1)
        B = np.where(m.batch == 2, 1, -1)
        C = {"G": G, "S": S, "B": B, "GxS": G * S, "GxB": G * B, "BxS": B * S, "GxBxS": G * B * S}
        for region, sel in [("autosomes", df.Chromosome.isin(AUTO)), ("chrX", df.Chromosome == "X")]:
            X = 100 * df.loc[sel, cols].to_numpy(float)
            X = X[~np.isnan(X).any(1)]
            rec = {}
            for nm, v in C.items():
                d = X @ v / 4.0  # mean(+) - mean(-)
                rec[nm] = dict(rms=np.sqrt(np.mean(d ** 2)), ge2=np.mean(np.abs(d) >= 2) * 100,
                               ge5=np.mean(np.abs(d) >= 5) * 100)
            # genotype-orthogonal balanced splits (overlap 2 with mutant set)
            mut = set(np.where(G == 1)[0])
            orth_ms = []
            for comb in itertools.combinations(range(8), 4):
                if 0 not in comb:
                    continue
                if len(mut & set(comb)) != 2:
                    continue
                a = np.zeros(8, bool); a[list(comb)] = True
                d = X[:, a].mean(1) - X[:, ~a].mean(1)
                orth_ms.append(np.mean(d ** 2))
            orth_ms = np.array(orth_ms)
            assert len(orth_ms) == 18
            nulls = ["GxS", "GxB", "BxS", "GxBxS"]
            for stat in ["rms", "ge2", "ge5"]:
                null_vals = [rec[n][stat] for n in nulls]
                r = dict(context=ctx, mark=mark, region=region, n=len(X), stat=stat,
                         G=round(rec["G"][stat], 3), S=round(rec["S"][stat], 3), B=round(rec["B"][stat], 3),
                         null_min=round(min(null_vals), 3), null_max=round(max(null_vals), 3),
                         S_rank_among_S_and_4_interactions=int(1 + sum(v > rec["S"][stat] for v in null_vals)),
                         B_rank_among_B_and_4_interactions=int(1 + sum(v > rec["B"][stat] for v in null_vals)))
                if stat == "rms":
                    r["S_rank_among_18_genotype_orthogonal_splits"] = int(1 + (orth_ms > rec["S"]["rms"] ** 2 + 1e-12).sum())
                rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(f"{OUT}/v3_orthogonal.tsv", sep="\t", index=False)
print(out.to_string())
a = out[(out.region == "autosomes") & (out.stat == "rms")]
print("autosomal S rank among S+4 interactions (rms):", a.S_rank_among_S_and_4_interactions.value_counts().sort_index().to_dict())
print("autosomal S rank among 18 genotype-orthogonal splits (rms):", a.S_rank_among_18_genotype_orthogonal_splits.tolist())
print("end", datetime.datetime.utcnow().isoformat(), "UTC")
