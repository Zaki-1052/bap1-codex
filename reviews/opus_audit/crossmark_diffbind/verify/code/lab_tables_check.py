# research/reviews/opus_audit/crossmark_diffbind/verify/code/lab_tables_check.py
# Independent recomputation of lab DiffBind table summaries (counts, bulk stats, co-location)
# directly from the lab *_diffbind_results.txt files. Written by the verifier, not reusing auditor code.
import pandas as pd, numpy as np, datetime, sys
print("start", datetime.datetime.utcnow().isoformat())
base = "/data2/rs_256/workdir/DPA"
tabs = {
 "K27me3_inK27ac": f"{base}/in_K27ac/K27me3_inK27ac_Bap1_adult/K27me3_inK27ac_Bap1_adult_diffbind_results.txt",
 "ATAC_inK27ac": f"{base}/in_K27ac/ATAC_inK27ac_Bap1/ATAC_inK27ac_Bap1_diffbind_results.txt",
 "K27ac_inK27ac": f"{base}/in_K27ac/K27ac_inK27ac_Bap1_adult/K27ac_inK27ac_Bap1_adult_diffbind_results.txt",
 "K27ac_inK27me3": f"{base}/in_K27me3/K27ac_inK27me3_Bap1_adult/K27ac_inK27me3_Bap1_adult_diffbind_results.txt",
 "ATAC_inK27me3": f"{base}/in_K27me3/ATAC_inK27me3_Bap1/ATAC_inK27me3_Bap1_diffbind_results.txt",
 "K27me3_inK27me3": f"{base}/in_K27me3/K27me3_inK27me3_Bap1_adult/K27me3_inK27me3_Bap1_adult_diffbind_results.txt",
}
auto = [f"chr{i}" for i in range(1,20)]
rows=[]; d={}
for k,p in tabs.items():
    t = pd.read_csv(p, sep="\t"); d[k]=t
    t["dconc"] = t.Conc_mut - t.Conc_ctrl
    for scope, s in [("all", t), ("auto", t[t.seqnames.isin(auto)])]:
        sig = s[s.FDR <= 0.05]
        sig_lt = s[s.FDR < 0.05]
        rows.append(dict(table=k, scope=scope, n=len(s), up=int((sig.Fold>0).sum()), down=int((sig.Fold<0).sum()),
             up_lt=int((sig_lt.Fold>0).sum()), down_lt=int((sig_lt.Fold<0).sum()),
             frac_fold_pos=round((s.Fold>0).mean(),4), median_fold=round(s.Fold.median(),4),
             frac_dconc_pos=round((s.dconc>0).mean(),4), median_dconc=round(s.dconc.median(),4),
             sig_sign_disagree=int((np.sign(sig.Fold)!=np.sign(sig.dconc)).sum()),
             median_fold_minus_dconc=round((s.Fold-s.dconc).median(),4)))
out = pd.DataFrame(rows); print(out.to_string())
out.to_csv(sys.argv[1]+"/lab_table_summary_verify.tsv", sep="\t", index=False)

# Co-location in H3K27ac peaks: classify by lab K27ac_inK27ac calls; count K27me3 ups and ATAC downs.
def key(t): return t.seqnames+":"+t.start.astype(str)+"-"+t.end.astype(str)
ac = d["K27ac_inK27ac"].copy(); ac["k"]=key(ac)
ac["cls"] = np.where(ac.FDR<=0.05, np.where(ac.Fold<0,"ac_down","ac_up"), "ac_unch")
crows=[]
for other, direction in [("K27me3_inK27ac","up"),("ATAC_inK27ac","down"),("ATAC_inK27ac","up"),("K27me3_inK27ac","down")]:
    o = d[other].copy(); o["k"]=key(o)
    o["hit"] = (o.FDR<=0.05) & ((o.Fold>0) if direction=="up" else (o.Fold<0))
    m = ac[["k","cls","seqnames"]].merge(o[["k","hit"]], on="k", how="inner")
    for scope, mm in [("all", m), ("auto", m[m.seqnames.isin(auto)])]:
        for c,g in mm.groupby("cls"):
            crows.append(dict(other=other, direction=direction, scope=scope, ac_class=c, hits=int(g.hit.sum()), n=len(g), pct=round(100*g.hit.mean(),2)))
co = pd.DataFrame(crows); print(co.to_string())
co.to_csv(sys.argv[1]+"/colocalization_verify.tsv", sep="\t", index=False)
print("end", datetime.datetime.utcnow().isoformat())
