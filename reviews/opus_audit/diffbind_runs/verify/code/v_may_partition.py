# research/reviews/opus_audit/diffbind_runs/verify/code/v_may_partition.py
# DR5 check (own implementation): (a) are May-2025 and Aug-2025 P12 401 bp tables on
# the same windows with identical overall Conc? Targets: shrunken Fold and unshrunk ConcA-ConcB. (b) which 4+4 split of the eight
# libraries best reproduces each table's Fold, using the lab-saved per-library
# normalized counts of the matching full-peak run, mapped to windows by max overlap.
import sys, itertools, pandas as pd, numpy as np, bioframe as bf
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/diffbind_runs/verify/code")
from v_counts import load, tables
DPA="/data2/rs_256/workdir/DPA/early/"
cases = {"H2AK119ub": ("p12_ub_401_may25","p12_ub_401_aug25", DPA+"250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_normalized_counts.csv"),
         "H3K27me3": ("p12_me3_401_may25","p12_me3_401_aug25CT", DPA+"261031_P12_K27me3_fullpeak/261031_P12_K27me3_fullpeak_normalized_counts.csv")}
out=[]
for mark,(may,aug,nc) in cases.items():
    dm,_=load(tables[may]); da,_=load(tables[aug])
    km = dm.chr+":"+dm.start.astype(str); ka = da.chr+":"+da.start.astype(str)
    same = set(km)==set(ka)
    m = dm.assign(k=km).merge(da.assign(k=ka)[["k","Conc","Fold"]], on="k", suffixes=("_may","_aug"))
    print(f"{mark}: may rows {len(dm)}, aug rows {len(da)}, identical window sets {same}, joined {len(m)}, "
          f"max|Conc_may-Conc_aug| {np.abs(m.Conc_may-m.Conc_aug).max():.2e}, r(Fold may,aug) {np.corrcoef(m.Fold_may,m.Fold_aug)[0,1]:.3f}")
    c = pd.read_csv(nc, index_col=0).rename(columns={"seqnames":"chrom"})
    libs = [x for x in c.columns if x.startswith(("ctrl","mut"))]
    dm["Cdiff"]=dm.ConcA-dm.ConcB
    W = dm[["chr","start","end","Fold","Cdiff"]].rename(columns={"chr":"chrom"}).reset_index(drop=True); W["wid"]=W.index
    C = c[["chrom","start","end"]+libs].reset_index(drop=True); C["cid"]=C.index
    ov = bf.overlap(W, C, how="inner", suffixes=("","_c"), return_overlap=True)
    ov["olen"]=ov.overlap_end-ov.overlap_start
    ov = ov.sort_values("olen", ascending=False).drop_duplicates("wid")
    X = np.log2(C.loc[ov.cid_c.values, libs].values+1)
    Wfold_may = ov.Fold.values
    Wcd_may = ov.Cdiff.values
    Wfold_aug = da.assign(k=ka).set_index("k").loc[(ov.chrom+":"+ov.start.astype(str)).values, "Fold"].values
    print(f"  windows mapped to a full-peak region: {len(ov)}/{len(W)}")
    res=[]
    for A in itertools.combinations(range(8),4):
        if 0 not in A:  # each split once; libs[0] is always in group A, sign tested both ways
            continue
        B=[i for i in range(8) if i not in A]
        d = X[:,list(A)].mean(1)-X[:,B].mean(1)
        rm=np.corrcoef(d,Wfold_may)[0,1]; ra=np.corrcoef(d,Wfold_aug)[0,1]; rc=np.corrcoef(d,Wcd_may)[0,1]
        res.append(dict(mark=mark, groupA="+".join(libs[i] for i in A), groupB="+".join(libs[i] for i in B), r_may=rm, r_aug=ra, r_may_concdiff=rc))
    R=pd.DataFrame(res); R["abs_may"]=R.r_may.abs(); R["abs_cd"]=R.r_may_concdiff.abs(); R["abs_aug"]=R.r_aug.abs()
    print("  top splits vs MAY Fold:"); print(R.sort_values("abs_may",ascending=False).head(4)[["groupA","groupB","r_may"]].to_string(index=False))
    print("  top splits vs MAY ConcA-ConcB (unshrunk group-mean difference):"); print(R.sort_values("abs_cd",ascending=False).head(4)[["groupA","groupB","r_may_concdiff"]].to_string(index=False))
    print("  top splits vs AUG Fold:"); print(R.sort_values("abs_aug",ascending=False).head(3)[["groupA","groupB","r_aug"]].to_string(index=False))
    out.append(R)
pd.concat(out).round(4).to_csv(sys.argv[1],sep="\t",index=False)
