# research/reviews/opus_audit/diffbind_runs/code/inventory.py
# Inventory of candidate DiffBind result tables for the BAP1 manuscript panels
# 1B/1C/S1D-F (H2AK119ub), 2A/2B/S3B-C (H3K27ac), 3A/3B/S4B-C (H3K27me3).
# For every table: rows, interval width distribution, FDR<0.05 calls by Fold sign,
# chromosome set, file mtime and sha256 prefix. Read-only on lab files.
import hashlib, os, sys, datetime as dt
import pandas as pd, numpy as np

def log(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {msg}", flush=True)

DPA = "/data2/rs_256/workdir/DPA"
MAR = "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind"
RUNS = [
 # label, mark, age, path
 ("adult_ub_original_401", "H2AK119ub", "adult", f"{DPA}/original/H2AK119ub_adult_BAP1/H2AK119ub_adult_BAP1_diffbind_results.txt"),
 ("adult_ub_v2_401", "H2AK119ub", "adult", f"{DPA}/fin_forfigures/H2AK119ub_adult_BAP1_v2/H2AK119ub_adult_BAP1_v2_diffbind_results.txt"),
 ("adult_ub_v3_401", "H2AK119ub", "adult", f"{DPA}/fin_forfigures/H2AK119ub_adult_BAP1_v3/H2AK119ub_adult_BAP1_v3_diffbind_results.txt"),
 ("adult_ub_fullpeak_ap", "H2AK119ub", "adult", f"{MAR}/K119ub_diffbind_results_summit_appended_ap.txt"),
 ("adult_ub_earlylate_401", "H2AK119ub", "dev", f"{DPA}/earlylate_v2/earlylate_v2_diffbind_results.txt"),
 ("p12_ub_early_2025-05", "H2AK119ub", "P12", f"{DPA}/early/H2AK119ub_early_BAP1/H2AK119ub_early_BAP1_diffbind_results.txt"),
 ("p12_ub_08052025", "H2AK119ub", "P12", f"{DPA}/early/K119ub_P12_08052025/K119ub_P12_08052025_diffbind_results.txt"),
 ("p12_ub_250823", "H2AK119ub", "P12", f"{DPA}/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results.txt"),
 ("p12_ub_250823_ap", "H2AK119ub", "P12", f"{DPA}/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results_ap.txt"),
 ("p12_ub_261008_originaldb", "H2AK119ub", "P12", f"{DPA}/early/261008_P12K119ub_originaldb/261008_P12K119ub_originaldb_diffbind_results.txt"),
 ("adult_ac_401", "H3K27ac", "adult", f"{DPA}/fin_forfigures/H3K27ac_adult_BAP1/H3K27ac_adult_BAP1_diffbind_results.txt"),
 ("adult_ac_fullpeak_ap", "H3K27ac", "adult", f"{MAR}/K27ac_diffbind_results_summit_appended_ap.txt"),
 ("p12_ac_early_2025-05", "H3K27ac", "P12", f"{DPA}/early/H3K27ac_early_BAP1/H3K27ac_early_BAP1_diffbind_results.txt"),
 ("p12_ac_08052025", "H3K27ac", "P12", f"{DPA}/early/K27ac_P12_08052025/K27ac_P12_08052025_diffbind_results.txt"),
 ("p12_ac_261031_fullpeak", "H3K27ac", "P12", f"{DPA}/early/261031_P12_K27ac_fullpeak/261031_P12_K27ac_fullpeak_diffbind_results.txt"),
 ("adult_me3_401", "H3K27me3", "adult", f"{DPA}/fin_forfigures/H3K27me3_adult_BAP1/H3K27me3_adult_BAP1_diffbind_results.txt"),
 ("adult_me3_fullpeak_ap", "H3K27me3", "adult", f"{MAR}/K27me3_diffbind_results_summit_appended_ap.txt"),
 ("p12_me3_early_2025-05", "H3K27me3", "P12", f"{DPA}/early/H3K27me3_early_BAP1/H3K27me3_early_BAP1_diffbind_results.txt"),
 ("p12_me3_08052025_CT", "H3K27me3", "P12", f"{DPA}/early/K27me3_P12_08052025_CT/K27me3_P12_08052025_CT_diffbind_results.txt"),
 ("p12_me3_261031_fullpeak", "H3K27me3", "P12", f"{DPA}/early/261031_P12_K27me3_fullpeak/261031_P12_K27me3_fullpeak_diffbind_results.txt"),
]

def sha16(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]

rows = []
log("start")
for label, mark, age, p in RUNS:
    if not os.path.exists(p):
        log(f"MISSING {label} {p}")
        rows.append(dict(label=label, mark=mark, age=age, path=p, exists=False))
        continue
    with open(p) as fh:
        first = fh.readline().split("\t")
    headed = first[0] in ("seqnames", "Summit_Chr", "Peak_Chr")
    if headed:
        d = pd.read_csv(p, sep="\t")
    else:
        # headerless DiffBind report (older lab exports); DiffBind column order is
        # seqnames start end width strand Conc Conc_<group1> Conc_<group2> Fold p.value FDR,
        # with Fold = group1 - group2. Group names are not recorded in these files.
        d = pd.read_csv(p, sep="\t", header=None,
                        names=["seqnames","start","end","width","strand","Conc","Conc_g1_unnamed","Conc_g2_unnamed","Fold","p.value","FDR"])
    cols = list(d.columns)
    if "Peak_Start" in cols:
        width = d["Peak_End"] - d["Peak_Start"] + 1
        geom = "full_peak(Peak_*)"
    else:
        width = d["width"]
        geom = "seqnames/start/end"
    sig = d["FDR"] < 0.05
    up = int((sig & (d["Fold"] > 0)).sum()); down = int((sig & (d["Fold"] < 0)).sum())
    chrcol = "Peak_Chr" if "Peak_Chr" in cols else "seqnames"
    chroms = sorted(d[chrcol].astype(str).unique())
    nonauto = [c for c in chroms if c in ("chrX", "chrY", "chrM")]
    conc_cols = [c for c in cols if c.startswith("Conc_")]
    mt = dt.datetime.fromtimestamp(os.path.getmtime(p), dt.timezone.utc).strftime("%Y-%m-%d %H:%M")
    r = dict(label=label, mark=mark, age=age, path=p, exists=True, mtime_utc=mt, sha16=sha16(p), headed=headed,
             geometry=geom, conc_columns=";".join(conc_cols), rows=len(d),
             width_min=int(width.min()), width_median=float(width.median()), width_max=int(width.max()),
             n_width_401=int((width == 401).sum()),
             sig=int(sig.sum()), up=up, down=down,
             down_over_sig=round(down / max(1, int(sig.sum())), 4), down_over_rows=round(down / len(d), 4),
             up_over_rows=round(up / len(d), 4),
             n_chrom=len(chroms), nonautosomal=";".join(nonauto),
             summit_na=int(d["Summit_Start"].isna().sum()) if "Summit_Start" in cols else -1,
             fold_sign_vs_conc=int(((d[conc_cols[0]] - d[conc_cols[1]]) * d["Fold"] < 0).sum()) if len(conc_cols) == 2 else -1)
    rows.append(r)
    log(f"{label}: rows={len(d)} geom={geom} width[min/med/max]={r['width_min']}/{r['width_median']}/{r['width_max']} sig={r['sig']} up={up} down={down} conc={conc_cols} chroms={len(chroms)} nonauto={nonauto}")
out = pd.DataFrame(rows)
out.to_csv(sys.argv[1], sep="\t", index=False)
log(f"wrote {sys.argv[1]}")
