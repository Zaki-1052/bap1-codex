# research/reviews/opus_audit/seacr_adult/verify/mapq_thresholds.py
"""Optional extension of the MAPQ stratification to lower cutoffs (MAPQ >= 1, 2, 10, 30) for three libraries
(two from the 2025-04-01 run, one from 2024-07-25). For each cutoff t, take peaks where fragments with MAPQ < t make up
>= 20% of the all-fragment maximum at the column-6 region, and count whether column 5 is closer to the unfiltered or
the MAPQ >= t pileup. Uses point_max from pileup_verify.py (verified identical to the difference-array method).
Run: OMP_NUM_THREADS=3 /data2/codex/work/environments/astra/bin/python -I mapq_thresholds.py > logs/mapq_thresholds.log 2>&1"""
import datetime as dt
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pileup_verify as pv  # noqa: E402

SUB = "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/"
CASES = [("H3K27ac", "P60ctrl1", f"{pv.FRAG['H3K27ac']}/SRR37101558.parquet",
          SUB + "250401_index_1_Bap1_P60_ctrl3_H3K27ac_S31_L006_aligned_reads_treat.stringent.sort_subtracted.bed"),
         ("H3K27me3", "P60mut2", f"{pv.FRAG['H3K27me3']}/SRR37101543.parquet",
          SUB + "250401_index_8_Bap1_P60_mut4_H3K27me3_S38_L006_aligned_reads_treat.stringent.sort_subtracted.bed"),
         ("H2AK119ub", "P51ctrl1", f"{pv.FRAG['H2AK119ub']}/SRR37101573.parquet",
          SUB + "240725-index-1-BAP1-P51-ctrl-1-H2AK119ub_S1_L007_aligned_reads_treat.stringent.sort_subtracted.bed")]
CUTS = (1, 2, 10, 30)


def main():
    print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] start", flush=True)
    rows = []
    for mark, sid, frag, peaks in CASES:
        lib = pv.Lib(frag)
        pk, _ = pv.read_peaks(peaks)
        parts = []
        for c in range(1, 20):
            sub = pk[pk.c == c]
            if not len(sub):
                continue
            a, b = lib.bounds[c]
            left, span, q = lib.left[a:b], lib.span[a:b], lib.mapq[a:b]
            res = {"c5": sub.c5.to_numpy()}
            for name, keep in [("all", np.ones(left.size, bool))] + [(f"q{t}", q >= t) for t in CUTS]:
                l, r = np.sort(left[keep]), np.sort(left[keep] + span[keep])
                res[name] = pv.point_max(l, r, sub.rs.to_numpy(), sub.re.to_numpy())
            parts.append(pd.DataFrame(res))
        d = pd.concat(parts, ignore_index=True)
        for t in CUTS:
            qt = d[f"q{t}"]
            share = 1 - qt / d["all"].clip(lower=1)
            s = d[share >= 0.2]
            rows.append(dict(mark=mark, sid=sid, cutoff=t, n_peaks=len(d), exact_all=int((d.c5 == d["all"]).sum()),
                             exact_cut=int((d.c5 == qt).sum()), stratum_n=len(s),
                             closer_all=int(((s.c5 - s["all"]).abs() < (s.c5 - s[f"q{t}"]).abs()).sum()),
                             closer_cut=int(((s.c5 - s[f"q{t}"]).abs() < (s.c5 - s["all"]).abs()).sum()),
                             median_c5_over_cut=float((s.c5 / s[f"q{t}"].clip(lower=1)).median()) if len(s) else np.nan))
        del lib
    out = pd.DataFrame(rows)
    out.to_csv("results/mapq_thresholds.tsv", sep="\t", index=False)
    print(out.to_string(index=False))
    print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] done", flush=True)


if __name__ == "__main__":
    main()
