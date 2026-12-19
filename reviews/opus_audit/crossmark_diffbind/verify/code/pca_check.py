# research/reviews/opus_audit/crossmark_diffbind/verify/code/pca_check.py
# PCA on verifier's own q15 counts, DiffBind-like: log2 of depth-normalized counts (floor 1), prcomp centred.
# All tested sites vs the lab's FDR<=0.05 sites (what dba.plotPCA(contrast=1) plots).
import sys, datetime, numpy as np, pandas as pd
SCR, OUT = sys.argv[1], sys.argv[2]
print("start", datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
cls = pd.read_csv(f"{SCR}/class_counts.tsv", sep="\t"); cls = cls[cls.mapq=="q15"]
rows=[]
for key, mark in [("4H","H3K27ac"),("4C","H3K27me3")]:
    pk = pd.read_csv(f"{SCR}/peakcounts_{key}_q15.tsv.gz", sep="\t")
    cc = cls[cls.mark==mark].sort_values("sample")
    m = pk[cc["sample"].tolist()].to_numpy(float)
    sf = cc.total.to_numpy()/cc.total.mean()
    v = np.log2(np.maximum(m/sf, 1.0))
    geno = (cc.genotype=="mut").to_numpy().astype(float); dates = pd.get_dummies(cc.date).to_numpy(float)
    for sel_name, sel in [("all", np.ones(len(pk), bool)), ("lab_sig", (pk.FDR<=0.05).to_numpy())]:
        x = v[sel].T; x = x - x.mean(0)
        u, s, vt = np.linalg.svd(x, full_matrices=False); var = s**2/np.sum(s**2); scores = u*s
        for k in range(3):
            pc = scores[:,k]
            r_g = abs(np.corrcoef(pc, geno)[0,1])
            X = np.column_stack([np.ones(len(pc)), dates[:,1:]]); b,res,*_ = np.linalg.lstsq(X, pc, rcond=None)
            r2_date = 1 - np.sum((pc-X@b)**2)/np.sum((pc-pc.mean())**2)
            sep = (pc[geno==1].min() > pc[geno==0].max()) or (pc[geno==1].max() < pc[geno==0].min())
            rows.append(dict(panel=key, sites=sel_name, n_sites=int(sel.sum()), pc=k+1, var_pct=round(100*var[k],1),
                             abs_r_genotype=round(r_g,3), r2_date=round(r2_date,3), perfect_genotype_split=bool(sep)))
r = pd.DataFrame(rows); print(r.to_string(index=False)); r.to_csv(f"{OUT}/pca_verify.tsv", sep="\t", index=False)
print("end", datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
