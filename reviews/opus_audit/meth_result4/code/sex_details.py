# research/reviews/opus_audit/meth_result4/code/sex_details.py
"""Which autosomal features differ by sex, and how chrY features were tested.

Uses exact per-pool fractions (counts.py). For each autosomal feature the sex contrast S is tested
against the residual from the four interaction contrasts (OLS on ~ G + S + B, 4 residual df,
unmoderated) -- a transparent check that does not depend on limma moderation. Lists the
strongest autosomal sex differences per context with nearest annotated gene, and the chrY rows
with female coverage (female pools carry no Y chromosome; any Y calls there are mismapped reads).
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent.parent
RES = HERE / "results"
IDS = ['evoC-Bap1-ctrl-F', 'evoC-Bap1-ctrl-F-B2', 'evoC-Bap1-ctrl-M', 'evoC-Bap1-ctrl-M-B2',
       'evoC-Bap1-mut-F', 'evoC-Bap1-mut-F-B2', 'evoC-Bap1-mut-M', 'evoC-Bap1-mut-M-B2']
meta = pd.read_csv("/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/metadata.tsv", sep="\t").set_index("sample_id").loc[IDS]
G = np.where(meta.condition.eq("mutant"), 1, -1); S = np.where(meta.sex.eq("male"), 1, -1); B = np.where(meta.batch.eq(2), 1, -1)
X = np.column_stack([np.ones(8), G, S, B])
genes = pd.read_csv(RES / "counts_genes.tsv.gz", sep="\t", dtype={"Chromosome": str})[["Chromosome", "Start", "End", "name"]]
AUTO = [str(i) for i in range(1, 20)]

out, yrows = [], []
for ctx in ["genes", "shores", "shelves", "promoters", "cgi", "tss"]:
    t = pd.read_csv(RES / f"counts_{ctx}.tsv.gz", sep="\t", dtype={"Chromosome": str})
    n = t[[f"{s}|n" for s in IDS]].to_numpy(float)
    for m in ["mc", "hmc"]:
        f = 100 * t[[f"{s}|{m}" for s in IDS]].to_numpy(float) / np.where(n > 0, n, np.nan)
        a = t.Chromosome.isin(AUTO).to_numpy() & np.isfinite(f).all(axis=1)
        beta, res, *_ = np.linalg.lstsq(X, f[a].T, rcond=None)
        resid = f[a].T - X @ beta
        s2 = (resid ** 2).sum(axis=0) / 4
        se = np.sqrt(s2 / 8)  # SE of a +-1 coefficient in the balanced design
        tS = beta[2] / se
        p = 2 * stats.t.sf(np.abs(tS), 4)
        d = t.loc[a, ["Chromosome", "Start", "End", "name"]].copy()
        d["context"] = ctx; d["mark"] = m
        d["male_minus_female_pp"] = 2 * beta[2]; d["genotype_pp"] = 2 * beta[1]; d["t_sex_ols4"] = tS; d["p_sex_ols4"] = p
        out.append(d)
        if ctx == "genes" or True:
            yy = t[t.Chromosome.eq("Y")]
            for _, r in yy.iterrows():
                if m == "mc":
                    yrows.append(dict(context=ctx, chrom="Y", start=r.Start, end=r.End, name=r["name"],
                                      female_calls=int(sum(r[f"{s}|n"] for s in IDS if "-F" in s)),
                                      male_calls=int(sum(r[f"{s}|n"] for s in IDS if "-M" in s)),
                                      lab_mc_q=r.mc_q, lab_hmc_q=r.hmc_q, mc_delta=r.mc_delta, hmc_delta=r.hmc_delta))
allr = pd.concat(out, ignore_index=True)
summ = allr.groupby(["context", "mark"]).agg(n=("p_sex_ols4", "size"), p_lt_001=("p_sex_ols4", lambda x: int((x < .001).sum())),
                                            p_lt_01=("p_sex_ols4", lambda x: int((x < .01).sum()))).reset_index()
summ["expected_p_lt_001"] = summ.n * .001; summ["expected_p_lt_01"] = summ.n * .01
summ.to_csv(RES / "sex_autosomal_ols.tsv", sep="\t", index=False)
print(summ.to_string())
top = allr.sort_values("p_sex_ols4").groupby(["context", "mark"]).head(8)
top.to_csv(RES / "sex_autosomal_top.tsv", sep="\t", index=False, float_format="%.4g")
print(top[top.context.isin(["cgi", "genes"])].to_string())
pd.DataFrame(yrows).to_csv(RES / "chrY_rows.tsv", sep="\t", index=False, float_format="%.4g")
print(pd.DataFrame(yrows).to_string())
