# research/reviews/opus_audit/diffbind_runs/code/lab_consensus_origin.py
# Which peak files and rule rebuild the lab's own consensus BEDs in
# Func_annotation_v2/subtracted_bedfiles/consensus/Epi (K119ub_consensus*.bed,
# K27ac_consensus.bed, K27me3_consensus.bed)? Rule = rep_intersect.sh (multiinter
# >=2 per condition, merge, >=150 bp) + condition_merge.sh (union merge).
import csv, datetime as dt, os, subprocess, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
BT = "/data2/codex/work/environments/mariner_env/bin/bedtools"
SCR = "/data2/codex/work/scratch/opus_audit/diffbind_runs/consensus"
SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
def rows(name, sel=None):
    with open(os.path.join(SHEETS, name), encoding="utf-8-sig") as fh:
        r = [x for x in csv.DictReader(fh) if (x.get("SampleID") or "").strip()]
    return [x for x in r if sel is None or sel(x)]
def run(cmd, out):
    with open(out, "w") as fh: subprocess.run(cmd, shell=True, check=True, stdout=fh, executable="/bin/bash")
    return out
def cond_cons(files, tag, minsize):
    s = []
    for f in files:
        o = os.path.join(SCR, "lab_" + os.path.basename(f) + ".s.bed")
        if not os.path.exists(o): run(f"cut -f1-3 '{f}' | sort -k1,1 -k2,2n", o)
        s.append(o)
    m = run(f"{BT} multiinter -i {' '.join(s)} | awk 'BEGIN{{OFS=\"\\t\"}} $4>=2{{print $1,$2,$3}}' | sort -k1,1 -k2,2n | {BT} merge -i - | awk 'BEGIN{{OFS=\"\\t\"}} ($3-$2)>={minsize}'",
            os.path.join(SCR, f"lab_{tag}.min{minsize}.bed"))
    return m
def readset(p):
    d = pd.read_csv(p, sep="\t", header=None, usecols=[0,1,2]); return set(map(tuple, d.values.tolist()))
tests = [
 ("K119ub", "K119ubsamples_instance.csv", None, "all 6v6"),
 ("K119ub", "K119ubsamples_instance.csv", lambda x: x["SampleID"] not in ("P56ctrl","P56mut"), "5v5 without P56 pair"),
 ("K119ub", "K119ubsamples_instance.csv", lambda x: x["SampleID"] not in ("P56ctrl","P56mut","P68ctrl","P68mut"), "4v4 P51+P60"),
 ("K119ub", "K119ubsamples_instance.csv", lambda x: x["SampleID"] not in ("P60ctrl1","P60mut1","P60ctrl2","P60mut2"), "4v4 first8"),
 ("K27ac", "K27acsamples_instance.csv", None, "all 5v5"),
 ("K27me3", "K27me3samples_instance.csv", None, "all 4v4"),
]
res = []
for mark, sheet, sel, lab in tests:
    rr = rows(sheet, sel)
    for minsize in (0, 150):
        parts = []
        for c in ("ctrl", "mut"):
            parts.append(cond_cons([x["Peaks"].strip() for x in rr if x["Condition"] == c], f"{mark}_{lab.replace(' ','_')}_{c}", minsize))
        u = run(f"cat {parts[0]} {parts[1]} | sort -k1,1 -k2,2n | {BT} merge -i -", os.path.join(SCR, f"lab_{mark}_{lab.replace(' ','_')}_union.min{minsize}.bed"))
        ctrl_s, mut_s, uni = readset(parts[0]), readset(parts[1]), readset(u)
        for f in [x for x in os.listdir(EPI) if x.startswith(mark + "_")]:
            L = readset(os.path.join(EPI, f))
            best = max((len(L & S), nm) for nm, S in (("ctrl", ctrl_s), ("mut", mut_s), ("union", uni)))
            r = dict(mark=mark, candidate=lab, minsize=minsize, lab_file=f, lab_rows=len(L), best_match_set=best[1], matched=best[0], frac=round(best[0]/len(L),4))
            res.append(r); log(str(r))
pd.DataFrame(res).to_csv(sys.argv[1], sep="\t", index=False)
