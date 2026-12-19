# research/reviews/opus_audit/diffbind_runs/code/text_numbers.py
# Recompute every manuscript text statement in scope from each candidate run:
#  line 118 "12% of regions at the adult timepoint ... reduction in H2Aub (Figure 1C)"
#  line 60  "loss of H2Aub at 12% of heterochromatic loci"
#  line 118 "far fewer significantly dysregulated loci at P12 than in the adult"
#  line 136 "more H3K27ac peak regions lost than gained at both time points, more in adult"
#  line 144 "H3K27me3 became more perturbed over time and, at both ages, slightly more
#            ... downregulated than upregulated"
# Also reconciles the full-peak table with the downloaded K119ub_fullpeak_*.bed files.
import datetime as dt, os, subprocess, sys
import pandas as pd, numpy as np
BT = "/data2/codex/work/environments/mariner_env/bin/bedtools"
SCR = "/data2/codex/work/scratch/opus_audit/diffbind_runs"
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
inv = pd.read_csv(sys.argv[1], sep="\t")
H = ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]
def rd(p):
    first = open(p).readline().split("\t")[0]
    return pd.read_csv(p, sep="\t") if first in ("seqnames","Summit_Chr") else pd.read_csv(p, sep="\t", header=None, names=H)
rows = []
for _, r in inv.iterrows():
    d = rd(r.path)
    sig = d.FDR < 0.05
    up, dn = int((sig & (d.Fold > 0)).sum()), int((sig & (d.Fold < 0)).sum())
    rows.append(dict(label=r.label, mark=r.mark, age=r.age, rows=len(d), sig=int(sig.sum()), up=up, down=dn,
                     pct_up_of_rows=round(100*up/len(d), 2), pct_down_of_rows=round(100*dn/len(d), 2),
                     pct_down_of_sig=round(100*dn/max(1, int(sig.sum())), 2), down_over_up=round(dn/max(1, up), 3),
                     median_abs_fold_sig=round(float(d.Fold[sig].abs().median()), 3) if sig.any() else np.nan,
                     max_neglog10_fdr=round(float(-np.log10(d.FDR.min())), 2)))
    log(str(rows[-1]))
T = pd.DataFrame(rows); T.to_csv(sys.argv[2], sep="\t", index=False)

# full-peak table vs downloaded BEDs (Astra: BEDs come from the annotated workbook,
# which drops rows without a matched summit window)
full = pd.read_csv("/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt", sep="\t")
beds = {k: pd.read_csv(f"/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{k}.bed", sep="\t", header=None, usecols=[0,1,2], names=["c","s","e"]) for k in ("up","down","invariant")}
bkeys = set()
for k, b in beds.items(): bkeys |= set(zip(b.c, b.s, b.e))
fk = list(zip(full.Peak_Chr, full.Peak_Start, full.Peak_End))
inb = np.array([k in bkeys for k in fk])
log(f"full table rows {len(full)}; in BEDs (same 1-based coordinates) {inb.sum()}; not in BEDs {(~inb).sum()}")
nb = full[~inb]
log(f"rows not in BEDs: by chrom {nb.Peak_Chr.value_counts().to_dict()}; summit NA {int(nb.Summit_Start.isna().sum())}; FDR<0.05 down {int(((nb.FDR<0.05)&(nb.Fold<0)).sum())} up {int(((nb.FDR<0.05)&(nb.Fold>0)).sum())}")
log(f"BED rows: " + ", ".join(f"{k}={len(v)}" for k, v in beds.items()))

# 'heterochromatic loci' denominators for line 60: tested H2AK119ub regions that
# overlap control H3K27me3 consensus peaks (lab Epi/K27me3_ctrl.bed) with and
# without overlap of control H3K27ac (Epi/K27ac_ctrl.bed)
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
w = os.path.join(SCR, "full_ub_regions.bed")
# two rows (chrM, chrUn_GL456370) have Peak_Start 0: the 0-based BED start was read as 1-based
full.assign(s0=(full.Peak_Start - 1).clip(lower=0), i=np.arange(len(full)))[["Peak_Chr","s0","Peak_End","i"]].sort_values(["Peak_Chr","s0"]).to_csv(w, sep="\t", header=False, index=False)
def ov(b):
    o = subprocess.run(f"{BT} intersect -a {w} -b {b} -u", shell=True, check=True, capture_output=True, text=True).stdout
    return set(int(l.split("\t")[3]) for l in o.splitlines())
me3 = ov(os.path.join(EPI, "K27me3_ctrl.bed")); ac = ov(os.path.join(EPI, "K27ac_ctrl.bed"))
full["me3"] = [i in me3 for i in range(len(full))]; full["ac"] = [i in ac for i in range(len(full))]
dn = (full.FDR < 0.05) & (full.Fold < 0); up = (full.FDR < 0.05) & (full.Fold > 0)
for nm, m in (("all tested", np.ones(len(full), bool)), ("overlap ctrl H3K27me3", full.me3.values),
              ("overlap ctrl H3K27me3, no ctrl H3K27ac", (full.me3 & ~full.ac).values), ("overlap ctrl H3K27ac", full.ac.values)):
    log(f"full-peak adult H2AK119ub, {nm}: n={int(m.sum())} down={int((dn & m).sum())} ({100*(dn & m).sum()/m.sum():.1f}%) up={int((up & m).sum())} ({100*(up & m).sum()/m.sum():.1f}%)")
log(f"down regions overlapping ctrl H3K27me3: {int((dn & full.me3).sum())}/{int(dn.sum())} = {100*(dn & full.me3).sum()/dn.sum():.1f}%")
