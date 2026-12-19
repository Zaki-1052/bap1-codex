# research/reviews/opus_audit/crossmark_diffbind/verify/code/shares.py
# Class shares from the verifier's own recount (class_counts.tsv). Effects: log2(mut share / ctrl share)
# per collection date (genotype means within date), then mean over dates. Also within-control covariation.
import sys, datetime
import numpy as np, pandas as pd
SCR, OUT = sys.argv[1], sys.argv[2]
print("start", datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
c = pd.read_csv(f"{SCR}/class_counts.tsv", sep="\t")
cls = ["ac_peak","me3_peak","flank_me3","flank_ac","remote"]
for k in cls: c[f"sh_{k}"] = c[k] / c.total
c["sh_outside_own"] = np.where(c.mark=="H3K27ac", 1-c.sh_ac_peak, 1-c.sh_me3_peak)
pd.set_option("display.width", 250)
print(c[["sample","mark","genotype","date","mapq","total"]+[f"sh_{k}" for k in cls]].round(4).to_string(index=False))
rows=[]
for (mark,q), g in c.groupby(["mark","mapq"]):
    for k in cls+["outside_own"]:
        per=[]
        for d,h in g.groupby("date"):
            per.append(np.log2(h[h.genotype=="mut"][f"sh_{k}"].mean()/h[h.genotype=="ctrl"][f"sh_{k}"].mean()))
        rows.append(dict(mark=mark, mapq=q, cls=k, ctrl_share=g[g.genotype=="ctrl"][f"sh_{k}"].mean(),
                         mut_share=g[g.genotype=="mut"][f"sh_{k}"].mean(), mean_of_dates=np.mean(per),
                         per_date=";".join(f"{x:+.3f}" for x in per)))
r = pd.DataFrame(rows); print(r.round(4).to_string(index=False)); r.to_csv(f"{OUT}/class_shares_verify.tsv", sep="\t", index=False)
# Excess of the other-mark peak class over local flanks and remote reference, per date
ex=[]
for (mark,q), g in c.groupby(["mark","mapq"]):
    tgt = "me3_peak" if mark=="H3K27ac" else "ac_peak"
    fl = "flank_me3" if mark=="H3K27ac" else "flank_ac"
    for d,h in g.groupby("date"):
        m=h[h.genotype=="mut"]; ct=h[h.genotype=="ctrl"]
        def l(k): return np.log2(m[f"sh_{k}"].mean()/ct[f"sh_{k}"].mean())
        ex.append(dict(mark=mark, mapq=q, date=d, target=l(tgt), flank=l(fl), remote=l("remote"), outside_own=l("outside_own"),
                       excess_vs_flank=l(tgt)-l(fl), excess_vs_remote=l(tgt)-l("remote"), excess_vs_closure=l(tgt)-l("outside_own")))
ex = pd.DataFrame(ex); print(ex.round(3).to_string(index=False))
print(ex.groupby(["mark","mapq"])[["target","flank","remote","outside_own","excess_vs_flank","excess_vs_remote","excess_vs_closure"]].mean().round(3).to_string())
ex.to_csv(f"{OUT}/excess_by_date_verify.tsv", sep="\t", index=False)
# Density (fragments per Mb per million fragments) to see whether other-mark peaks are above background
import json; terr=json.load(open(f"{SCR}/territory_bp.json"))
for k in cls: c[f"dens_{k}"] = c[k]/c.total/(terr[k]/1e6)*1e6
print(c[c.mapq=="q15"].groupby(["mark","genotype"])[[f"dens_{k}" for k in cls]].mean().round(1).to_string())
# Within-control covariation: does other-mark-peak share track outside-own share across controls?
for mark in ["H3K27ac","H3K27me3"]:
    g = c[(c.mark==mark)&(c.mapq=="q15")]
    tgt = "sh_me3_peak" if mark=="H3K27ac" else "sh_ac_peak"
    for geno in ["ctrl","mut","all"]:
        h = g if geno=="all" else g[g.genotype==geno]
        x=np.log2(h.sh_outside_own.values); y=np.log2(h[tgt].values)
        b=np.polyfit(x,y,1)
        print(mark, geno, "n", len(h), "log-log slope of other-peak share on outside-own share", round(b[0],2), "intercept", round(b[1],3))
    ctrl=g[g.genotype=="ctrl"]; mut=g[g.genotype=="mut"]
    x=np.log2(ctrl.sh_outside_own.values); y=np.log2(ctrl[tgt].values); b=np.polyfit(x,y,1)
    resid = np.log2(mut[tgt].values) - np.polyval(b, np.log2(mut.sh_outside_own.values))
    print(mark, "mutant residuals from control line (log2):", np.round(resid,3), "mean", round(resid.mean(),3))
    print(g[["sample","genotype","date","sh_outside_own",tgt,"sh_remote"]].round(4).to_string(index=False))
c.to_csv(f"{OUT}/class_counts_verify.tsv", sep="\t", index=False)
print("end", datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
