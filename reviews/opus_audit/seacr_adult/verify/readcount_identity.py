# research/reviews/opus_audit/seacr_adult/verify/readcount_identity.py
"""Read-count identity check for the seacr_adult audit (verifier, independent of pileups).

Question 1 (SA3): does each adult lab library (file name) correspond to the public run the auditor assigned?
  Uses only counts: the lab Bowtie 2 log (/data/rs_256/workdir/logs/<lab>.bowtie2: input pairs and concordant pairs)
  against the public spot count (public_metadata.tsv). Trimming can only remove pairs, so lab_input / spots must be <= 1,
  and the H3K27me3 records show it sits at 0.979-0.994. A within-date assignment is accepted when exactly one same-date,
  same-mark run gives a ratio in (0.95, 1.0].
Question 2 (SA2): how do realigned input pairs and concordant (proper) pairs compare with the lab's, per library?
  Realigned counts: research/investigations/fragments/results/SRR*_complete.json (H2AK119ub, H3K27ac) and
  research/investigations/ub_composition/other_assays/results/align_records/SRR*_complete.json (H3K27me3).

Run: /data2/codex/work/environments/astra/bin/python -I readcount_identity.py > logs/readcount_identity.log 2>&1
"""
import csv
import datetime as dt
import json
import os
import re

import pandas as pd

OUT = os.path.dirname(os.path.abspath(__file__))
SHEETS = "/data2/rs_256/workdir/DPA/samplesheets"
LOGS = "/data/rs_256/workdir/logs"
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
REC = {"H2AK119ub": "/data2/codex/research/investigations/fragments/results",
       "H3K27ac": "/data2/codex/research/investigations/fragments/results",
       "H3K27me3": "/data2/codex/research/investigations/ub_composition/other_assays/results/align_records"}
SHEET_OF = {"H2AK119ub": "K119ubsamples_instance.csv", "H3K27ac": "K27acsamples_instance.csv",
            "H3K27me3": "K27me3samples_instance.csv"}
AUDITOR_MAP = "/data2/codex/research/reviews/opus_audit/seacr_adult/results/class_summary.tsv"


def stamp(m):
    print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] {m}", flush=True)


def parse_bt2(path):
    txt = open(path).read()
    n_in = int(re.search(r"^(\d+) reads; of these:", txt, re.M).group(1))
    once = int(re.search(r"(\d+) \([\d.]+%\) aligned concordantly exactly 1 time", txt).group(1))
    multi = int(re.search(r"(\d+) \([\d.]+%\) aligned concordantly >1 times", txt).group(1))
    return n_in, once + multi


def main():
    stamp("start")
    meta = pd.read_csv(META, sep="\t")
    meta = meta[meta.public_name.str.contains("Late")].drop_duplicates("run_accession")
    aud = pd.read_csv(AUDITOR_MAP, sep="\t")
    rows = []
    for mark, sheet in SHEET_OF.items():
        with open(f"{SHEETS}/{sheet}", newline="", encoding="utf-8-sig") as fh:
            srows = list(csv.DictReader(fh))
        libs = meta[meta.public_name.str.startswith(mark + "Late")]
        for r in srows:
            bam = os.path.basename(r["bamReads"].strip())
            lab = bam.replace("_aligned_reads.bam", "")
            date = "20" + lab[:2] + "-" + lab[2:4] + "-" + lab[4:6]
            n_in, conc = parse_bt2(f"{LOGS}/{lab}.bowtie2")
            # first attempt (logs/readcount_identity_attempt1.log) used all same-date runs of the mark; 7/30 were
            # ambiguous because a run of the other genotype also fell in range. Genotype is not under test here
            # (SA3 concerns same-date, same-genotype replicates), so candidates are restricted to the sheet genotype.
            geno_word = "Mut" if r["Condition"].strip() == "mut" else "Ctrl"
            same = libs[(libs.collection_date == date) & libs.public_name.str.contains(geno_word)]
            cands = []
            for lb in same.itertuples(index=False):
                ratio = n_in / lb.spots
                cands.append((lb.public_name, lb.run_accession, ratio))
            ok = [c for c in cands if 0.95 < c[2] <= 1.0]
            assigned = ok[0] if len(ok) == 1 else (None, None, None)
            rec_path = f"{REC[mark]}/{assigned[1]}_complete.json" if assigned[1] else None
            rec = json.load(open(rec_path)) if rec_path and os.path.exists(rec_path) else {}
            # second, independent fingerprint: realigned concordant pairs / lab concordant pairs for every same-date run
            # of the mark (either genotype); the matching run should sit within about 1% of 1.
            prop = []
            for lb in libs[libs.collection_date == date].itertuples(index=False):
                p = f"{REC[mark]}/{lb.run_accession}_complete.json"
                if os.path.exists(p):
                    prop.append((lb.public_name, json.load(open(p))["proper"] / conc))
            prop.sort(key=lambda x: abs(x[1] - 1))
            a = aud[(aud["mark"] == mark) & (aud.sid == r["SampleID"])].iloc[0]
            rows.append(dict(
                mark=mark, sid=r["SampleID"], cond=r["Condition"], lab_library=lab, date=date,
                lab_input_pairs=n_in, lab_concordant=conc,
                candidates=";".join(f"{c[0]}:{c[2]:.4f}" for c in cands), n_candidates_in_range=len(ok),
                proper_closest=prop[0][0], proper_closest_ratio=prop[0][1],
                proper_next_ratio=prop[1][1] if len(prop) > 1 else None,
                proper_all=";".join(f"{p[0]}:{p[1]:.4f}" for p in prop),
                count_assigned=assigned[0], count_assigned_run=assigned[1], lab_input_over_spots=assigned[2],
                realigned_input_pairs=rec.get("all_pairs"), realigned_proper=rec.get("proper"),
                realigned_input_over_lab=(rec["all_pairs"] / n_in) if rec else None,
                realigned_proper_over_lab_concordant=(rec["proper"] / conc) if rec else None,
                auditor_assigned=a.assigned_public, agrees_with_auditor=(assigned[0] == a.assigned_public)))
    out = pd.DataFrame(rows)
    out.to_csv(f"{OUT}/results/readcount_identity.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out.drop(columns=["candidates", "proper_all"]).to_string(index=False))
    print(f"unique spot-count assignment (same genotype): {(out.n_candidates_in_range == 1).sum()}/{len(out)}; "
          f"agreement with auditor: {int(out.agrees_with_auditor.sum())}/{len(out)}")
    print(f"proper-pair fingerprint closest run == auditor: {int((out.proper_closest == out.auditor_assigned).sum())}/{len(out)}; "
          f"closest ratio range {out.proper_closest_ratio.min():.4f}-{out.proper_closest_ratio.max():.4f}; "
          f"next-closest |ratio-1| min {(out.proper_next_ratio - 1).abs().min():.4f}")
    for d, g in out.groupby("date"):
        print(f"  {d}: realigned_proper/lab_concordant {g.realigned_proper_over_lab_concordant.min():.4f}-"
              f"{g.realigned_proper_over_lab_concordant.max():.4f}; realigned_input/lab_input "
              f"{g.realigned_input_over_lab.min():.4f}-{g.realigned_input_over_lab.max():.4f}")
    stamp("done")


if __name__ == "__main__":
    main()
