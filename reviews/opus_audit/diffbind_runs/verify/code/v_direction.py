# research/reviews/opus_audit/diffbind_runs/verify/code/v_direction.py
# Direction check for headerless 401 bp tables: correlate their Fold with the
# Fold of the headed (Conc_mut/Conc_ctrl) full-peak table at overlapping regions.
import sys, pandas as pd, numpy as np, bioframe as bf
sys.path.insert(0, "/data2/codex/research/reviews/opus_audit/diffbind_runs/verify/code")
from v_counts import load, tables
pairs = [("adult_ub_401_v2","adult_ub_full"),("adult_ub_401_original","adult_ub_full"),("adult_ub_401_v3","adult_ub_full"),
         ("p12_ub_401_aug25","p12_ub_full_250823"),("p12_ub_401_may25","p12_ub_full_250823"),
         ("adult_ac_401","adult_ac_full"),("p12_ac_401_aug25","p12_ac_full_261031"),("p12_ac_401_may25","p12_ac_full_261031"),
         ("adult_me3_401","adult_me3_full"),("p12_me3_401_aug25CT","p12_me3_full_261031"),("p12_me3_401_may25","p12_me3_full_261031")]
res=[]
for a,b in pairs:
    da,_ = load(tables[a]); db,hb = load(tables[b]); assert hb
    # headed table: confirm Fold = Conc_mut - Conc_ctrl
    # DiffBind 3 Fold is the DESeq2 log2FC, not exactly the Conc difference; check sign agreement on calls
    sb = db.FDR<0.05; sa = da.FDR<0.05
    agree_b = (np.sign(db.Fold[sb])==np.sign(db.Conc_mut[sb]-db.Conc_ctrl[sb])).mean() if sb.any() else np.nan
    agree_a = (np.sign(da.Fold[sa])==np.sign(da.ConcA[sa]-da.ConcB[sa])).mean() if sa.any() else np.nan
    A = da[["chr","start","end","Fold","FDR"]].copy(); B = db[["chr","start","end","Fold","FDR"]].copy()
    ov = bf.overlap(A, B, how="inner", suffixes=("_a","_b"), cols1=("chr","start","end"), cols2=("chr","start","end"))
    ov = ov.drop_duplicates(subset=["chr_a","start_a","end_a"])
    r = np.corrcoef(ov.Fold_a, ov.Fold_b)[0,1]
    s = ((ov.FDR_a<0.05)&(ov.FDR_b<0.05))
    agree = (np.sign(ov.Fold_a[s])==np.sign(ov.Fold_b[s])).mean() if s.any() else np.nan
    res.append(dict(headerless=a, headed=b, foldsign_vs_concdiff_headed=round(agree_b,4), foldsign_vs_concAminusB_headerless=round(agree_a,4) if sa.any() else np.nan, n_overlap=len(ov), r_fold=round(r,3), n_both_sig=int(s.sum()), sign_agree_both_sig=round(agree,4) if s.any() else np.nan))
out=pd.DataFrame(res); print(out.to_string(index=False)); out.to_csv(sys.argv[1],sep="\t",index=False)
