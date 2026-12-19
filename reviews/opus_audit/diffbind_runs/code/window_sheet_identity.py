# research/reviews/opus_audit/diffbind_runs/code/window_sheet_identity.py
# Which sample sheet (peak files) generated the consensus behind each 401 bp
# DiffBind run?  DiffBind's default dba.count builds a consensus of merged peaks
# present in >=2 samples (minOverlap=2), then re-centres each region on its
# summit (summits=200). With the right peak files, (a) every 401 bp window lies
# inside one consensus region, (b) each region holds one window, and (c) the
# region count exceeds the table rows only by blacklisted or zero-count regions.
import csv, datetime as dt, os, subprocess, sys
import pandas as pd, numpy as np

BT = "/data2/codex/work/environments/mariner_env/bin/bedtools"
SCR = "/data2/codex/work/scratch/opus_audit/diffbind_runs/consensus"
SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"
SUB = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles"
DPA = "/data2/rs_256/workdir/DPA"
H = ["seqnames","start","end","width","strand","Conc","Conc_g1","Conc_g2","Fold","p.value","FDR"]

def log(m):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {m}", flush=True)

def sheet_peaks(name, first_n=None, cond=False):
    rows = []
    with open(os.path.join(SHEETS, name), encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            if (r.get("SampleID") or "").strip():
                rows.append(r)
    if first_n:
        rows = rows[:first_n]
    out = []
    for r in rows:
        p = (r.get("Peaks") or "").strip()
        if not os.path.exists(p):
            alt = os.path.join(SUB, "P12", os.path.basename(p))
            if os.path.exists(alt):
                p = alt
            else:
                raise FileNotFoundError(p)
        out.append(p)
    return out

def diffbind_consensus(files, tag):
    lab = os.path.join(SCR, tag + ".labelled")
    with open(lab, "w") as out:
        for i, f in enumerate(files):
            for line in open(f):
                c = line.rstrip("\n").split("\t")
                if len(c) >= 3:
                    out.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{i}\n")
    o = os.path.join(SCR, tag + ".dbcons.bed")
    with open(o, "w") as fh:
        subprocess.run(f"sort -k1,1 -k2,2n {lab} | {BT} merge -i - -c 4 -o count_distinct | awk 'BEGIN{{OFS=\"\\t\"}} $4>=2{{print $1,$2,$3}}'",
                       shell=True, check=True, stdout=fh, executable="/bin/bash")
    return o

def read_run(p):
    first = open(p).readline().split("\t")[0]
    d = pd.read_csv(p, sep="\t") if first == "seqnames" else pd.read_csv(p, sep="\t", header=None, names=H)
    return d

def test(run_label, run_path, cand_label, files):
    tag = f"{run_label}__{cand_label}"
    cons = diffbind_consensus(files, tag)
    d = read_run(run_path)
    w = os.path.join(SCR, tag + ".windows.bed")
    # DiffBind 1-based inclusive [start,end] -> BED [start-1, end)
    d.assign(s0=d.start - 1)[["seqnames","s0","end"]].sort_values(["seqnames","s0"]).to_csv(w, sep="\t", header=False, index=False)
    r = subprocess.run(f"{BT} intersect -a {w} -b {cons} -f 1.0 -c", shell=True, check=True, capture_output=True, text=True, executable="/bin/bash").stdout
    inside = sum(1 for l in r.splitlines() if int(l.split("\t")[-1]) >= 1)
    r2 = subprocess.run(f"sort -k1,1 -k2,2n {cons} | {BT} intersect -a - -b {w} -c", shell=True, check=True, capture_output=True, text=True, executable="/bin/bash").stdout
    per = np.array([int(l.split("\t")[-1]) for l in r2.splitlines()])
    res = dict(run=run_label, candidate=cand_label, n_peak_files=len(files), consensus_regions=len(per), run_rows=len(d),
               windows_fully_inside=inside, frac_windows_inside=round(inside / len(d), 4),
               regions_with_0_windows=int((per == 0).sum()), regions_with_1=int((per == 1).sum()), regions_with_2plus=int((per >= 2).sum()))
    log(str(res)); return res

K = "K119ubsamples_instance.csv"
runs = [
 ("adult_ub_original_401", f"{DPA}/original/H2AK119ub_adult_BAP1/H2AK119ub_adult_BAP1_diffbind_results.txt",
   [("first8_P56_P68_P51", sheet_peaks(K, 8)), ("6v6_instance", sheet_peaks(K)), ("4v4_v3_P51_P60", sheet_peaks("K119ubsamples_instance_v3.csv"))]),
 ("adult_ub_v2_401", f"{DPA}/fin_forfigures/H2AK119ub_adult_BAP1_v2/H2AK119ub_adult_BAP1_v2_diffbind_results.txt",
   [("first8_P56_P68_P51", sheet_peaks(K, 8)), ("6v6_instance", sheet_peaks(K)), ("4v4_v3_P51_P60", sheet_peaks("K119ubsamples_instance_v3.csv"))]),
 ("adult_ub_v3_401", f"{DPA}/fin_forfigures/H2AK119ub_adult_BAP1_v3/H2AK119ub_adult_BAP1_v3_diffbind_results.txt",
   [("first8_P56_P68_P51", sheet_peaks(K, 8)), ("6v6_instance", sheet_peaks(K)), ("4v4_v3_P51_P60", sheet_peaks("K119ubsamples_instance_v3.csv"))]),
 ("adult_ac_401", f"{DPA}/fin_forfigures/H3K27ac_adult_BAP1/H3K27ac_adult_BAP1_diffbind_results.txt",
   [("5v5_instance", sheet_peaks("K27acsamples_instance.csv"))]),  # Juan_K27acsamples_instance.csv (3v3, P108) peak files absent on EC2
 ("adult_me3_401", f"{DPA}/fin_forfigures/H3K27me3_adult_BAP1/H3K27me3_adult_BAP1_diffbind_results.txt",
   [("4v4_instance", sheet_peaks("K27me3samples_instance.csv"))]),
 ("p12_ub_08052025", f"{DPA}/early/K119ub_P12_08052025/K119ub_P12_08052025_diffbind_results.txt",
   [("4v4_P12", sheet_peaks("P12_K119ubsamples_instance.csv"))]),
 ("p12_ac_early_2025-05", f"{DPA}/early/H3K27ac_early_BAP1/H3K27ac_early_BAP1_diffbind_results.txt",
   [("3v3_P12_instance", sheet_peaks("P12_K27acsamples_instance.csv")), ("4v4_08052025", sheet_peaks("K27acsamples_P12_08052025.csv"))]),
 ("p12_ac_08052025", f"{DPA}/early/K27ac_P12_08052025/K27ac_P12_08052025_diffbind_results.txt",
   [("3v3_P12_instance", sheet_peaks("P12_K27acsamples_instance.csv")), ("4v4_08052025", sheet_peaks("K27acsamples_P12_08052025.csv"))]),
 ("p12_me3_08052025_CT", f"{DPA}/early/K27me3_P12_08052025_CT/K27me3_P12_08052025_CT_diffbind_results.txt",
   [("4v4_P12_instance", sheet_peaks("P12_K27me3samples_instance.csv"))]),
]
out = []
log("start")
for rl, rp, cands in runs:
    for cl, files in cands:
        out.append(test(rl, rp, cl, files))
pd.DataFrame(out).to_csv(sys.argv[1], sep="\t", index=False)
log(f"wrote {sys.argv[1]}")
