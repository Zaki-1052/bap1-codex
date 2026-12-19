# research/reviews/opus_audit/rederive_offsets_background/verify/code/v_background_hox.py
"""Key numbers (b) and (c) from the verifier's own class counts (v_class_counts.py output).
(b) b = s_U/t_U (U = quiet_inter + quiet_genic), Y = (s_D - b t_D)/b (D = me3_only); log2 Y_mut/Y_ctrl under
    several poolings; exact and first-order forms of the background algebra.
(c) per pair (Ctrl i vs Mut i): R_x = (s_x,mut - t_x)/(s_x,ctrl - t_x); adj = log2(R_hox/R_quiet); raw = log2 share ratio.
Usage: python v_background_hox.py COUNTS.tsv OUTPREFIX"""
import sys, time
import numpy as np, pandas as pd
D = pd.read_csv(sys.argv[1], sep="\t"); outp = sys.argv[2]
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
D["geno"] = np.where(D.library.str.contains("Ctrl"), "ctrl", "mut")
D["num"] = D.library.str.extract(r"(\d+)$").astype(int)
tD = D.t_me3_only.iloc[0]; tU = D.t_quiet_inter.iloc[0] + D.t_quiet_genic.iloc[0]; tH = D.t_hox.iloc[0]
D["sD"] = D.me3_only / D.readable; D["sU"] = (D.quiet_inter + D.quiet_genic) / D.readable; D["sH"] = D.hox / D.readable
Y = lambda sD, sU: (sD - (sU / tU) * tD) / (sU / tU)
print(f"t_D {tD:.6f} t_U {tU:.6f} t_hox {tH:.7f}")
print(D[["library", "date", "readable", "sD", "sU", "sH"]].to_string(index=False))
res = []
m = D.groupby("geno")[["sD", "sU"]].mean()
yc, ym = Y(m.loc["ctrl", "sD"], m.loc["ctrl", "sU"]), Y(m.loc["mut", "sD"], m.loc["mut", "sU"])
res.append(("mean_of_library_shares", yc, ym, np.log2(ym / yc)))
s = D.groupby("geno")[["me3_only", "quiet_inter", "quiet_genic", "readable"]].sum()
yc2 = Y(s.loc["ctrl", "me3_only"] / s.loc["ctrl", "readable"], (s.loc["ctrl", "quiet_inter"] + s.loc["ctrl", "quiet_genic"]) / s.loc["ctrl", "readable"])
ym2 = Y(s.loc["mut", "me3_only"] / s.loc["mut", "readable"], (s.loc["mut", "quiet_inter"] + s.loc["mut", "quiet_genic"]) / s.loc["mut", "readable"])
res.append(("summed_counts", yc2, ym2, np.log2(ym2 / yc2)))
dd = []
for d, g in D.groupby("date"):
    mm = g.groupby("geno")[["sD", "sU"]].mean()
    dd.append(np.log2(Y(mm.loc["mut", "sD"], mm.loc["mut", "sU"]) / Y(mm.loc["ctrl", "sD"], mm.loc["ctrl", "sU"])))
    print("date", d, round(dd[-1], 4))
res.append(("date_paired_mean", np.nan, np.nan, float(np.mean(dd))))
print("date-level SD", round(float(np.std(dd, ddof=1)), 4), "SE", round(float(np.std(dd, ddof=1) / np.sqrt(len(dd))), 4))
R = pd.DataFrame(res, columns=["pooling", "Y_ctrl", "Y_mut", "log2_mut_over_ctrl"])
R.to_csv(f"{outp}_background.tsv", sep="\t", index=False)
print(R.to_string(index=False))

# background algebra, mean-of-library-shares pooling
sDc, sDm = m.loc["ctrl", "sD"], m.loc["mut", "sD"]
bc0, bm0 = m.loc["ctrl", "sU"] / tU, m.loc["mut", "sU"] / tU
first = np.log2(sDm / sDc)
print(f"log2 sD mut/ctrl (first-order term) {first:.4f}; pure-background b_ctrl {bc0:.4f} b_mut {bm0:.4f}")
ex = lambda bc, bm: np.log2((sDm - bm * tD) / (sDc - bc * tD)) + np.log2(bc / bm)
fo = lambda bc, bm: first + np.log2(bc / bm)
print(f"pure-background point: exact {ex(bc0, bm0):.4f} first-order {fo(bc0, bm0):.4f}")
for b in (0.05, 0.1, 0.3, 0.5, bc0):
    print(f"equal b={b:.3f}: exact {ex(b, b):.4f} (first-order {first:.4f})")
bounds = []
for bc in np.linspace(0.1, bc0, 200):
    for bm in np.linspace(0.1, bm0, 200):
        bounds.append((np.log2(bc / bm), ex(bc, bm) - fo(bc, bm)))
B = np.array(bounds)
print(f"error range over b in [0.1, pure-background bound] (ctrl bound {bc0:.3f}, mut bound {bm0:.3f}): {B[:,1].min():.3f} to {B[:,1].max():.3f}")
sel = np.abs(B[:, 0]) <= 0.6
print(f"  max |error| where |log2(bc/bm)|<=0.6: {np.abs(B[sel,1]).max():.3f}")

# (c) Hox per pair
pr = []
for d, g in D.groupby("date"):
    for n in sorted(g.num.unique()):
        c = g[(g.geno == "ctrl") & (g.num == n)]; mu = g[(g.geno == "mut") & (g.num == n)]
        if len(c) != 1 or len(mu) != 1:
            continue
        c, mu = c.iloc[0], mu.iloc[0]
        Rh = (mu.sH - tH) / (c.sH - tH); Rq = (mu.sU - tU) / (c.sU - tU)
        pr.append({"date": d, "pair": n, "e_hox_ctrl": c.sH / tH, "e_hox_mut": mu.sH / tH, "raw_log2": np.log2(mu.sH / c.sH),
                   "R_hox": Rh, "R_quiet": Rq, "adj": np.log2(Rh / Rq), "quiet_raw_log2": np.log2(mu.sU / c.sU)})
P = pd.DataFrame(pr)
P.to_csv(f"{outp}_hox_pairs.tsv", sep="\t", index=False)
print(P.round(4).to_string(index=False))
print(f"mean adj {P.adj.mean():.4f}; n negative {int((P.adj < 0).sum())}/{len(P)}; mean raw {P.raw_log2.mean():.4f}; "
      f"dilution-null Hox-minus-quiet {P.raw_log2.mean() - P.quiet_raw_log2.mean():.4f}")
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
