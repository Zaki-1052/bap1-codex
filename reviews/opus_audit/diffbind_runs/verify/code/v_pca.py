# research/reviews/opus_audit/diffbind_runs/verify/code/v_pca.py
# DR4 check (own implementation): PCA of lab-saved per-library normalized counts,
# all consensus regions vs FDR<0.05 regions, for the three P12 full-peak runs.
# log2(x+1), centred, unscaled (as DiffBind's default plot). Reports variance shares
# and separation (|difference of group means on the PC| / pooled within-group SD)
# for genotype and collection run (2023 = sheet replicates 1-2, 2024 = 3-4).
import sys, pandas as pd, numpy as np
DPA="/data2/rs_256/workdir/DPA/early/"
runs = {"H2AK119ub":"250823_Bap1_early_K119ub", "H3K27ac":"261031_P12_K27ac_fullpeak", "H3K27me3":"261031_P12_K27me3_fullpeak"}
def sep(scores, g):
    a=scores[g]; b=scores[~g]
    sd=np.sqrt(((a.var(ddof=1)*(len(a)-1))+(b.var(ddof=1)*(len(b)-1)))/(len(a)+len(b)-2))
    return abs(a.mean()-b.mean())/sd
rows=[]
for mark,r in runs.items():
    c=pd.read_csv(f"{DPA}{r}/{r}_normalized_counts.csv", index_col=0)
    res=pd.read_csv(f"{DPA}{r}/{r}_diffbind_results.txt", sep="\t")
    libs=[x for x in c.columns if x.startswith(("ctrl","mut"))]
    geno=np.array([x.startswith("mut") for x in libs]); batch=np.array([int(x[-1])<=2 for x in libs])
    key=lambda d: d.seqnames.astype(str)+":"+d.start.astype(str)+"-"+d.end.astype(str)
    sigk=set(key(res[res.FDR<0.05]))
    ck=key(c)
    for subset,mask in [("all", np.ones(len(c),bool)), ("FDR<0.05", ck.isin(sigk).values)]:
        X=np.log2(c.loc[mask,libs].values+1).T
        X=X-X.mean(0)
        U,S,Vt=np.linalg.svd(X, full_matrices=False)
        ve=S**2/np.sum(S**2); sc=U*S
        for pc in range(2):
            rows.append(dict(mark=mark, subset=subset, n_regions=int(mask.sum()), PC=pc+1, var_pct=round(100*ve[pc],1),
                sep_genotype=round(sep(sc[:,pc],geno),2), sep_collection=round(sep(sc[:,pc],batch),2)))
out=pd.DataFrame(rows); print("libs:",libs); print(out.to_string(index=False)); out.to_csv(sys.argv[1],sep="\t",index=False)
