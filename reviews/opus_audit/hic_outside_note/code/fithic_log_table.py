# research/reviews/opus_audit/hic_outside_note/code/fithic_log_table.py
"""Tabulate FitHiC2 run statistics from the lab's FitHiC.fithic.log files (100 kb Fig 7 runs and 250 kb S9 runs)."""
import re, sys
import pandas as pd
EXP = "/data2/rs_256/hic/cool/exploratory/polycomb_loops_development"
S9 = "/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/results/dispersion_vs_compartment/fithic"
runs = [("fig7_100kb", tp, c, f"{EXP}/{d}/{c}_100_out/FitHiC.fithic.log")
        for tp, d in (("adult", "fithic_trans"), ("P13", "fithic_trans_P13")) for c in ("ctrl", "mut")]
runs += [("S9_250kb", tp, c, f"{S9}/{tp}_{c}/FitHiC.fithic.log") for tp in ("adult", "P13") for c in ("ctrl", "mut")]
pat = {"intra_pairs": r"Observed, Intra-chr in range: pairs= (\d+)", "intra_sum": r"Observed, Intra-chr in range: pairs= \d+\s+totalCount= (\d+)",
       "inter_pairs": r"Observed, Inter-chr all: pairs= (\d+)", "inter_sum": r"Observed, Inter-chr all: pairs= \d+\s+totalCount= (\d+)",
       "interChrProb": r"Interchromosomal probability is ([0-9.e+-]+)", "bias_q05": r"5th quantile of biases: ([0-9.e+-]+)",
       "bias_q50": r"50th quantile of biases: ([0-9.e+-]+)", "bias_q95": r"95th quantile of biases: ([0-9.e+-]+)",
       "loci_total": r"Out of (\d+) loci", "loci_discarded": r"loci (\d+) were discarded"}
rows = []
for run, tp, c, f in runs:
    t = open(f).read(); r = dict(run=run, timepoint=tp, cond=c, log=f)
    for k, p in pat.items():
        m = re.search(p, t); r[k] = float(m.group(1)) if m else None
    r["trans_fraction"] = r["inter_sum"] / (r["inter_sum"] + r["intra_sum"])
    r["mean_count_per_nonzero_inter_pair"] = r["inter_sum"] / r["inter_pairs"]
    rows.append(r)
d = pd.DataFrame(rows); d.to_csv(sys.argv[1], sep="\t", index=False); print(d.drop(columns="log").to_string(index=False))
