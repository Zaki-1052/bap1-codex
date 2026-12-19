# research/reviews/opus_audit/diffbind_runs/code/consensus_identity.py
# Which peak files and which consensus rule produced the regions of each
# full-peak DiffBind table?  Rebuild candidate consensus sets from the SEACR
# files named in the lab sample sheets with two rules:
#   (M) Methods / rep_intersect.sh + condition_merge.sh: per condition, bedtools
#       multiinter, keep intervals covered by >=2 replicates, merge, optional
#       drop <150 bp; then merge control and mutant sets (union).
#   (D) DiffBind internal default (minOverlap=2): merge all peaks of all samples,
#       keep merged regions supported by >=2 samples (coordinates = merged span).
# Compare with Peak_Start/Peak_End of the full-peak tables (DiffBind reports
# 1-based starts; BED starts are 0-based, so we compare start-1).
import csv, datetime as dt, os, subprocess, sys, tempfile
import pandas as pd

BT = "/data2/codex/work/environments/mariner_env/bin/bedtools"
SCR = "/data2/codex/work/scratch/opus_audit/diffbind_runs/consensus"
os.makedirs(SCR, exist_ok=True)
SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"

def log(m):
    print(f"[{dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%d %H:%M:%S')} UTC] {m}", flush=True)

def sheet(name):
    rows = []
    with open(os.path.join(SHEETS, name), encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            if r.get("SampleID", "").strip():
                rows.append({k: (v or "").strip() for k, v in r.items()})
    return rows

def sh(cmd, out):
    with open(out, "w") as fh:
        subprocess.run(cmd, shell=True, check=True, stdout=fh, executable="/bin/bash")
    return out

def sorted_copy(p, tag):
    o = os.path.join(SCR, tag + "_" + os.path.basename(p) + ".sorted.bed")
    if not os.path.exists(o):
        sh(f"cut -f1-3 '{p}' | sort -k1,1 -k2,2n", o)
    return o

def methods_rule(files, tag, minsize):
    s = [sorted_copy(f, tag) for f in files]
    mi = sh(f"{BT} multiinter -i {' '.join(s)}", os.path.join(SCR, tag + ".multiinter"))
    m = sh(f"awk 'BEGIN{{OFS=\"\\t\"}} $4>=2{{print $1,$2,$3}}' {mi} | sort -k1,1 -k2,2n | {BT} merge -i -",
           os.path.join(SCR, tag + ".merged"))
    if minsize:
        return sh(f"awk 'BEGIN{{OFS=\"\\t\"}} ($3-$2)>={minsize}' {m}", os.path.join(SCR, tag + f".min{minsize}"))
    return m

def union(a, b, tag):
    return sh(f"cat {a} {b} | sort -k1,1 -k2,2n | {BT} merge -i -", os.path.join(SCR, tag + ".union.bed"))

def diffbind_rule(files, tag):
    s = [sorted_copy(f, tag) for f in files]
    # label each peak with its sample, merge overlapping peaks (book-ended peaks
    # are merged by bedtools; DiffBind behaviour at touching ends may differ),
    # count distinct samples per merged region
    lab = os.path.join(SCR, tag + ".labelled")
    with open(lab, "w") as out:
        for i, f in enumerate(s):
            for line in open(f):
                c = line.rstrip("\n").split("\t")
                out.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{i}\n")
    return sh(f"sort -k1,1 -k2,2n {lab} | {BT} merge -i - -c 4 -o count_distinct | awk 'BEGIN{{OFS=\"\\t\"}} $4>=2{{print $1,$2,$3}}'",
              os.path.join(SCR, tag + ".diffbind_minoverlap2.bed"))

def readbed(p):
    d = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    return set(zip(d.c, d.s, d.e))

def compare(table, bedset, label, out):
    t = pd.read_csv(table, sep="\t")
    keys0 = set(zip(t.Peak_Chr.astype(str), t.Peak_Start.astype(int) - 1, t.Peak_End.astype(int)))
    keys1 = set(zip(t.Peak_Chr.astype(str), t.Peak_Start.astype(int), t.Peak_End.astype(int)))
    r = dict(table=os.path.basename(table), consensus=label, table_rows=len(t), table_distinct=len(keys0),
             consensus_rows=len(bedset), exact_start_minus1=len(keys0 & bedset), exact_start_asis=len(keys1 & bedset))
    r["frac_table_matched"] = round(max(r["exact_start_minus1"], r["exact_start_asis"]) / len(keys0), 4)
    out.append(r); log(str(r))

TABLES = {
 "ub": "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt",
 "ac": "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/K27ac_diffbind_results_summit_appended_ap.txt",
 "me3": "/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/K27me3_diffbind_results_summit_appended_ap.txt",
 "p12ac": "/data2/rs_256/workdir/DPA/early/261031_P12_K27ac_fullpeak/261031_P12_K27ac_fullpeak_diffbind_results_ap.txt",
 "p12me3": "/data2/rs_256/workdir/DPA/early/261031_P12_K27me3_fullpeak/261031_P12_K27me3_fullpeak_diffbind_results_ap.txt",
 "p12ub": "/data2/rs_256/workdir/DPA/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results_ap.txt",
}
CANDS = {
 "ub": ["K119ubsamples_instance.csv", "K119ubsamples_instance_v3.csv"],
 "ac": ["K27acsamples_instance.csv"],
 "me3": ["K27me3samples_instance.csv"],
 "p12ac": ["K27acsamples_P12_08052025.csv", "P12_K27acsamples_instance.csv"],
 "p12me3": ["P12_K27me3samples_instance.csv"],
 "p12ub": ["P12_K119ubsamples_instance.csv", "K119ubsamples_P12_08052025.csv"],
}
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
LAB = {"ub": ["K119ub_consensus.bed", "K119ub_consensus_v3.bed"], "ac": ["K27ac_consensus.bed"], "me3": ["K27me3_consensus.bed"]}

out = []
log("start")
for key, table in TABLES.items():
    for lb in LAB.get(key, []):
        compare(table, readbed(os.path.join(EPI, lb)), "lab_file:" + lb, out)
    for sname in CANDS[key]:
        rows = sheet(sname)
        missing = [r["Peaks"] for r in rows if not os.path.exists(r["Peaks"])]
        if missing:
            log(f"MISSING peak files for {sname}: {missing}"); continue
        tag = f"{key}_{sname.replace('.csv','')}"
        files = {c: [r["Peaks"] for r in rows if r["Condition"] == c] for c in ("ctrl", "mut")}
        log(f"{tag}: ctrl={len(files['ctrl'])} mut={len(files['mut'])}")
        for minsize in (0, 150):
            a = methods_rule(files["ctrl"], tag + "_ctrl", minsize)
            b = methods_rule(files["mut"], tag + "_mut", minsize)
            u = union(a, b, tag + f"_min{minsize}")
            compare(table, readbed(u), f"methods_rule(min{minsize}):{sname}", out)
        d = diffbind_rule(files["ctrl"] + files["mut"], tag + "_all")
        compare(table, readbed(d), f"diffbind_minOverlap2:{sname}", out)
pd.DataFrame(out).to_csv(sys.argv[1], sep="\t", index=False)
log(f"wrote {sys.argv[1]}")
