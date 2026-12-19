# research/reviews/opus_audit/diffbind_runs/verify/code/v_replay_compare.py
# Compare the auditor's DiffBind 3.16.0 replay outputs with the archived lab tables
# (own join on chr/start/end; checks call counts and sign agreement).
import sys, pandas as pd, numpy as np
R="/data2/codex/research/reviews/opus_audit/diffbind_runs/results/rerun/"
D="/data2/rs_256/workdir/DPA/early/"
COLS=["seqnames","start","end","width","strand","Conc","Conc_mut","Conc_ctrl","Fold","p.value","FDR"]
def rd(p):
    first=open(p).readline() if not p.endswith(".gz") else pd.read_csv(p,sep="\t",nrows=0).columns[0]
    return pd.read_csv(p,sep="\t") if str(first).startswith("seqnames") else pd.read_csv(p,sep="\t",header=None,names=COLS)
for rep, arc in [("rerun_full_results.txt.gz", D+"250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results.txt"),
                 ("rerun_401_results.txt.gz", D+"261008_P12K119ub_originaldb/261008_P12K119ub_originaldb_diffbind_results.txt"),
                 ("rerun_401_results.txt.gz", D+"K119ub_P12_08052025/K119ub_P12_08052025_diffbind_results.txt")]:
    a=rd(R+rep); b=rd(arc)
    for d in (a,b): d["k"]=d.seqnames.astype(str)+":"+d.start.astype(str)+"-"+d.end.astype(str)
    m=a.merge(b,on="k",suffixes=("_rep","_arc"))
    print(f"{rep} vs {arc.split('/')[-1]}: rows {len(a)}/{len(b)}, joined {len(m)}; calls rep {int((a.FDR<0.05).sum())} (up {int(((a.FDR<0.05)&(a.Fold>0)).sum())}), arc {int((b.FDR<0.05).sum())} (up {int(((b.FDR<0.05)&(b.Fold>0)).sum())}); "
          f"max|dFDR| {np.abs(m.FDR_rep-m.FDR_arc).max():.2e}; max|dConc| {np.abs(m.Conc_rep-m.Conc_arc).max():.2e}; max|dFold| {np.abs(m.Fold_rep-m.Fold_arc).max():.2e}; sign agree {(np.sign(m.Fold_rep)==np.sign(m.Fold_arc)).mean():.5f}")
