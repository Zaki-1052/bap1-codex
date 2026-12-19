# research/reviews/opus_audit/diffbind_runs/code/lab_consensus_subsets.py
# Which subset of the six adult H2AK119ub control (and mutant) SEACR files
# rebuilds Epi/K119ub_ctrl.bed and K119ub_mut.bed under rep_intersect.sh
# (multiinter >=2, merge, >=150 bp)?
import csv, datetime as dt, itertools, os, subprocess, sys
import pandas as pd
BT = "/data2/codex/work/environments/mariner_env/bin/bedtools"
SCR = "/data2/codex/work/scratch/opus_audit/diffbind_runs/consensus"
EPI = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
def log(m): print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)
with open("/data2/rs_256/workdir/DPA/samplesheets/K119ubsamples_instance.csv", encoding="utf-8-sig") as fh:
    rows = [r for r in csv.DictReader(fh) if r["SampleID"].strip()]
def readset(p):
    d = pd.read_csv(p, sep="\t", header=None, usecols=[0,1,2]); return set(map(tuple, d.values.tolist()))
res = []
for cond, labfile in (("ctrl", "K119ub_ctrl.bed"), ("mut", "K119ub_mut.bed")):
    L = readset(os.path.join(EPI, labfile))
    rr = [r for r in rows if r["Condition"] == cond]
    for k in (6, 5, 4, 3):
        for sub in itertools.combinations(rr, k):
            files = []
            for r in sub:
                o = os.path.join(SCR, "lab_" + os.path.basename(r["Peaks"].strip()) + ".s.bed")
                if not os.path.exists(o):
                    subprocess.run(f"cut -f1-3 '{r['Peaks'].strip()}' | sort -k1,1 -k2,2n > {o}", shell=True, check=True, executable="/bin/bash")
                files.append(o)
            out = subprocess.run(f"{BT} multiinter -i {' '.join(files)} | awk 'BEGIN{{OFS=\"\\t\"}} $4>=2{{print $1,$2,$3}}' | sort -k1,1 -k2,2n | {BT} merge -i - | awk 'BEGIN{{OFS=\"\\t\"}} ($3-$2)>=150'",
                                 shell=True, check=True, capture_output=True, text=True, executable="/bin/bash").stdout
            S = set(tuple([l.split("\t")[0], int(l.split("\t")[1]), int(l.split("\t")[2])]) for l in out.splitlines())
            m = len(S & L)
            r = dict(condition=cond, lab_file=labfile, lab_rows=len(L), subset="+".join(x["SampleID"] for x in sub), n=k, rebuilt_rows=len(S), matched=m, jaccard=round(m / len(S | L), 4))
            res.append(r)
            if r["jaccard"] > 0.95: log(str(r))
d = pd.DataFrame(res).sort_values("jaccard", ascending=False)
d.to_csv(sys.argv[1], sep="\t", index=False)
log("top per condition:\n" + d.groupby("condition").head(3).to_string())
