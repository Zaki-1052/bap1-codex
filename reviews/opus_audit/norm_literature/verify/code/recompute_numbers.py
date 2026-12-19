# research/reviews/opus_audit/norm_literature/verify/code/recompute_numbers.py
"""Independent recomputation of the numbers behind findings NL3 and the key_numbers list.

1. Class share changes (mean over 4 collection dates) from the Opus O1 table, and the
   break-even x and per-genome read changes at the x values used in review.md §5 R2.
2. E. coli ratio CI -> log2; immunoblot +/-25% -> log2; lab offset -> percent.
3. Mapping of an epitope-level global fold change F to x when a fraction b of control
   reads is untargeted background that does not change: x = log2(F(1-b) + b).
4. Paired-t power: SD of within-date difference needed to detect 10% / 15% with 6 pairs.
5. Per-genome class changes on the background-bin scale (x from background_bins.py).
"""
import numpy as np
import pandas as pd
from statsmodels.stats.power import TTestPower

O1 = "/data2/codex/research/investigations/ub_composition/results/date_effects.tsv"
BG = "/data2/codex/research/reviews/opus_audit/norm_literature/verify/results/background_bins.tsv"

d = pd.read_csv(O1, sep="\t")
d = d[d.mark == "H2AK119ubLate"]
assert len(d) == 4, d
cols = {"DiffBind-gained peaks": "ov_up", "Control active sites": "active",
        "Control H3K27me3-only domains": "me3_only", "DiffBind-lost peaks": "ov_down",
        "Quiet chromatin (all)": "quiet"}
share = {k: d[v].mean() for k, v in cols.items()}
per_date = {k: d[v].round(3).tolist() for k, v in cols.items()}

bg = pd.read_csv(BG, sep="\t")
x_bg_rle = bg[bg.width == 15000].x_rle.mean()
x_bg_tmm = bg[bg.width == 15000].x_tmm.mean()

xs = {"lab -0.276": -0.276, "depth 0": 0.0, "E. coli +0.225": 0.225,
      "bg-bin RLE": x_bg_rle, "bg-bin TMM": x_bg_tmm, "ESC 1.5x, b=0": np.log2(1.5),
      "ESC 1.5x, b=0.5": np.log2(1.5 * 0.5 + 0.5)}
rows = []
for k, s in share.items():
    r = {"class": k, "share_change": round(s, 4), "break_even_x": round(-s, 4), "per_date": per_date[k]}
    for lab, x in xs.items():
        r[lab] = round(s + x, 3)
    rows.append(r)
tab = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print("== 1. class shares (mean of 4 dates) and per-genome read change at x")
print(tab.to_string(index=False))
print("   x values:", {k: round(v, 4) for k, v in xs.items()})

print("== 2. conversions")
print("   E. coli ratio CI 0.95-1.44 -> log2", round(np.log2(0.95), 3), round(np.log2(1.44), 3), "; point 1.17 ->", round(np.log2(1.17), 3))
print("   blot +/-25% -> log2", round(np.log2(0.75), 3), round(np.log2(1.25), 3))
print("   lab offset -0.276 -> mutant/control total", round(2 ** -0.276, 4), "=", round(100 * (1 - 2 ** -0.276), 1), "% less")
print("   Fursova 1.5x/2x ->", round(np.log2(1.5), 3), round(np.log2(2), 3), "; Kolovos 3x ->", round(np.log2(3), 3))

print("== 3. x implied by an epitope fold change F when control background fraction is b")
for F in (1.5, 2.0, 3.0):
    print("   F=%.1f: " % F + ", ".join("b=%.1f x=%.3f" % (b, np.log2(F * (1 - b) + b)) for b in (0, 0.2, 0.4, 0.5, 0.6)))
for F in (1.5, 2.0):
    # background fraction above which DiffBind-lost peaks still fall per genome (reads)
    s = share["DiffBind-lost peaks"]
    b_star = (F - 2 ** (-s)) / (F - 1)
    print(f"   F={F}: lost peaks (share {s:.3f}) stop falling only if x >= {-s:.3f}, i.e. b <= {b_star:.3f}")

print("== 3b. per-date per-genome changes: lab scale (track offsets) and background-bin RLE scale (15 kb)")
lab_off = {"2023-09-27": -0.299, "2024-01-03": -0.435, "2024-07-25": -0.170, "2025-05-14": -0.200}  # lab_trace §1 per-date offsets
bgd = bg[bg.width == 15000].set_index("date")
for _, r in d.sort_values("date").iterrows():
    dt = r["date"]
    print(f"   {dt}: lab active {r.active + lab_off[dt]:+.3f}, lab domains {r.me3_only + lab_off[dt]:+.3f}; "
          f"bg-RLE x {bgd.loc[dt, 'x_rle']:+.3f}: domains {r.me3_only + bgd.loc[dt, 'x_rle']:+.3f}, "
          f"quiet {r.quiet + bgd.loc[dt, 'x_rle']:+.3f}, lost {r.ov_down + bgd.loc[dt, 'x_rle']:+.3f}")

print("== 4. paired t power, 6 within-date comparisons, alpha 0.05 two-sided, 80% power")
d_needed = TTestPower().solve_power(nobs=6, alpha=0.05, power=0.8, alternative="two-sided")
for pct in (10, 15):
    eff = np.log2(1 + pct / 100)
    sd_diff = eff / d_needed
    print(f"   {pct}%: log2 {eff:.4f}; required SD of within-date difference {sd_diff:.3f}; per-reaction SD {sd_diff/np.sqrt(2):.3f}")
print(f"   standardized effect needed d = {d_needed:.3f}")
