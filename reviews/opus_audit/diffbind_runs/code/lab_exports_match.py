# research/reviews/opus_audit/diffbind_runs/code/lab_exports_match.py
# Which archived run does each lab DPA export (consensus/{adult,P12}_DPA/*) come from?
# Match exported up/down BED rows to the FDR<0.05 rows of each candidate run.
import datetime as dt, os
import pandas as pd
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
C = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus"
inv = pd.read_csv("/data2/codex/research/reviews/opus_audit/diffbind_runs/results/run_inventory.tsv", sep="\t")
H = ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]
def rd(p):
    f = open(p).readline().split("\t")[0]
    d = pd.read_csv(p, sep="\t") if f in ("seqnames","Summit_Chr") else pd.read_csv(p, sep="\t", header=None, names=H)
    if "Peak_Start" in d.columns:
        d = d.rename(columns={"Peak_Chr":"c","Peak_Start":"s","Peak_End":"e"})
    else:
        d = d.rename(columns={"seqnames":"c","start":"s","end":"e"})
    return d
runs = {r.label: rd(r.path) for r in inv.itertuples()}
exports = [("adult_DPA/default_summits/H2AK119ub_%s.bed", ["adult_ub_original_401","adult_ub_v2_401","adult_ub_v3_401"]),
           ("adult_DPA/default_summits/adult_K27ac_%s.bed", ["adult_ac_401"]),
           ("adult_DPA/default_summits/adult_K27me3_%s.bed", ["adult_me3_401"]),
           ("P12_DPA/default_summits/P12_H3K27ac_%s.bed", ["p12_ac_early_2025-05","p12_ac_08052025"]),
           ("P12_DPA/default_summits/P12_H3K27me3_%s.bed", ["p12_me3_early_2025-05","p12_me3_08052025_CT"]),
           ("adult_DPA/fullpeak_summits/adult_H2AK119ub_fullpeak_%s.bed", ["adult_ub_fullpeak_ap"]),
           ("adult_DPA/fullpeak_summits/adult_H2AK119ub_v3_fullpeak_%s.bed", ["adult_ub_fullpeak_ap"]),
           ("P12_DPA/fullpeak_summits/P12_H2AK119ub_fullpeak_%s.bed", ["p12_ub_250823_ap"])]
for pat, cands in exports:
    for k in ("up", "down"):
        p = os.path.join(C, pat % k)
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0,1,2], names=["c","s","e"])
        B = set(zip(b.c, b.s, b.e)); B1 = set(zip(b.c, b.s - 1, b.e)) | set(zip(b.c, b.s + 1, b.e))
        for cl in cands:
            d = runs[cl]; sig = d[(d.FDR < 0.05) & ((d.Fold > 0) if k == "up" else (d.Fold < 0))]
            S = set(zip(sig.c, sig.s, sig.e))
            ex = len(B & S); near = len(B1 & S)
            auto = sig[~sig.c.isin(["chrX","chrY","chrM"]) & ~sig.c.str.contains("_")]
            log(f"{pat % k}: rows={len(b)} | {cl} {k} calls={len(sig)} (autosomal {len(auto)}): exact={ex} start+-1={near}; export chroms={sorted(b.c.unique())[-3:]}")
