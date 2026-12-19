# research/reviews/opus_audit/seacr_adult/verify/summarize.py
"""Summary numbers for verify/README.md from the verifier's result tables.
Run: /data2/codex/work/environments/astra/bin/python -I summarize.py > logs/summarize.log 2>&1"""
import datetime as dt

import pandas as pd

print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] start", flush=True)
v = pd.read_csv("results/variants_chr11_19.tsv", sep="\t")
m = pd.read_csv("results/mapq_autosomes.tsv", sep="\t")
rc = pd.read_csv("results/readcount_identity.tsv", sep="\t")
ib = pd.read_csv("results/identity_best.tsv", sep="\t")
rep = pd.read_csv("results/replicate_summary.tsv", sep="\t")
is0401 = m.sid.str.startswith("P60") & m["mark"].isin(["H3K27ac", "H3K27me3"])
print("A. chr11+chr19, every peak, per variant (ranges over 30 files)")
for var, g in v.groupby("variant"):
    print(f"  {var}: n {g.c5_n.min()}-{g.c5_n.max()}; c5 exact {g.c5_exact.min()}-{g.c5_exact.max()} "
          f"({(g.c5_exact / g.c5_n).min():.3f}-{(g.c5_exact / g.c5_n).max():.3f}); within10 "
          f"{(g.c5_within10 / g.c5_n).min():.3f}-{(g.c5_within10 / g.c5_n).max():.3f}; c5 median "
          f"{g.c5_median.min():.3f}-{g.c5_median.max():.3f}; c5 sd {g.c5_sd_log2.min():.3f}-{g.c5_sd_log2.max():.3f}; "
          f"c4 single-block median {g.c4_single_median.min():.3f}-{g.c4_single_median.max():.3f}; "
          f"edge+contiguous {(g.edge_and_contig / g.edge_n).min():.3f}-{(g.edge_and_contig / g.edge_n).max():.3f}")
a = v[v.variant == "all_dup"].set_index(["mark", "sid"])
print("  all_dup c4 single-block median, 2025-04-01 files:",
      a[a.index.get_level_values(1).str.startswith("P60") & a.index.get_level_values(0).isin(["H3K27ac", "H3K27me3"])]
      .c4_single_median.round(4).tolist())
print("B. all autosomes, every peak: all_dup vs MAPQ>=30")
m["frac_all"] = m.exact_all / m.n_peaks
m["frac_q30"] = m.exact_q30 / m.n_peaks
print(f"  peaks per file {m.n_peaks.min()}-{m.n_peaks.max()} (total {m.n_peaks.sum()}); exact all "
      f"{m.frac_all.min():.3f}-{m.frac_all.max():.3f}; exact q30 {m.frac_q30.min():.3f}-{m.frac_q30.max():.3f}; "
      f"q30 fewer exact in {(m.exact_q30 < m.exact_all).sum()}/30 files")
for lab, g in (("2025-04-01", m[is0401]), ("other runs", m[~is0401])):
    print(f"  {lab}: share>=0.2 n {g.share20_n.sum()}, closer to all {g.share20_closer_to_all.sum()}, closer to q30 "
          f"{g.share20_closer_to_q30.sum()}; median c5/all {g.share20_median_c5_over_all.min():.3f}-"
          f"{g.share20_median_c5_over_all.max():.3f}; median c5/q30 {g.share20_median_c5_over_q30.min():.2f}-"
          f"{g.share20_median_c5_over_q30.max():.2f}; mean (all-c5)/c5 {g.mean_rel_diff_all.min():+.4f} to "
          f"{g.mean_rel_diff_all.max():+.4f}")
print("C. identity")
print(f"  read counts (same date and genotype, lab input/spots in (0.95,1]): unique {int((rc.n_candidates_in_range == 1).sum())}/30, "
      f"agree with auditor {int(rc.agrees_with_auditor.sum())}/30; lab_input/spots {rc.lab_input_over_spots.min():.4f}-"
      f"{rc.lab_input_over_spots.max():.4f}")
x = rc[rc.sid.isin(["P51ctrl1", "P51ctrl2"]) & (rc["mark"] == "H2AK119ub")]
print("  240725 H2AK119ub controls:", x[["lab_library", "candidates", "count_assigned"]].to_string(index=False))
print(f"  pileup chr11+chr19 best library agrees with read-count map {int(ib.agree.sum())}/30; SD {ib.sd.min():.4f}-"
      f"{ib.sd.max():.4f}; runner-up gap {ib.gap.min():.3f}-{ib.gap.max():.3f}")
for d, g in rc.groupby("date"):
    print(f"  {d}: realigned proper / lab concordant {g.realigned_proper_over_lab_concordant.min():.4f}-"
          f"{g.realigned_proper_over_lab_concordant.max():.4f}")
print("D. exact replication of the auditor's sampled peaks")
print(f"  {len(rep)} file-variant pairs; identical per-peak values {rep.identical_to_auditor.sum()}/{rep.n.sum()}")
print(f"[{dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M:%S} UTC] done", flush=True)
