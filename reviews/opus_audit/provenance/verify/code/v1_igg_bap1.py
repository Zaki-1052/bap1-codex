# /data2/codex/research/reviews/opus_audit/provenance/verify/code/v1_igg_bap1.py
# Verifier check for PROV-1 key numbers. Recompute the Bap1 floxed-interval coverage ratio of the two IgG bigWigs by a
# different route from the auditor (per-base bw.values() summed with NaN->0, instead of bw.intervals() overlap
# arithmetic), and put the IgG tracks on the same bigWig-coverage scale as the plotted adult H2AK119ub tracks
# (apples-to-apples: the auditor compared IgG bigWig coverage with H2AK119ub fragment-midpoint counts).
# Also reports the within-IgG mut/ctrl ratio of ratios and a crude Poisson/binomial check using a pair-equivalent
# count (signal / signal-per-read-pair, from the Bowtie2 log of the best ctrl candidate; an approximation only).
# Intervals: Astra's marker_coordinates.tsv (bap1_6_12 and left/right flanks). Read-only.
import datetime, numpy as np, pyBigWig
from scipy.stats import binom
D = ("chr14", 31254032, 31256791); L = ("chr14", 31251449, 31253575); R = ("chr14", 31257288, 31259944)
LD = D[2] - D[1]; LF = (L[2] - L[1]) + (R[2] - R[1])
def vsum(bw, c, s, e):
    v = np.array(bw.values(c, s, e), dtype=float); v[np.isnan(v)] = 0.0; return float(v.sum())
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
tracks = {"IgG_ctrl": "/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_ctrl.bw",
          "IgG_mut": "/media/rs_256/anjali_tests/pearson_corr/IgG_aligned_reads_mut.bw"}
for g in ["Ctrl", "Mut"]:
    for i in range(1, 7):
        tracks[f"plotted_H2AK119ub{g}{i}"] = f"/data/rs_256/genomewide_plots/H2AK119ub{g}{i}.bw"
res = {}
print("track\tdeleted_sum\tflank_sum\tdensity_ratio")
for k, p in tracks.items():
    bw = pyBigWig.open(p)
    d = vsum(bw, *D); f = vsum(bw, *L) + vsum(bw, *R)
    tot = None
    if k.startswith("IgG"):
        # autosomal total from stored intervals (value x length); per-base values() over whole chromosomes is too slow
        tot = 0.0
        for c in [f"chr{j}" for j in range(1, 20)]:
            a = np.array(bw.intervals(c), dtype=float); tot += float(((a[:, 1] - a[:, 0]) * a[:, 2]).sum())
    bw.close()
    r = (d / LD) / (f / LF) if f > 0 else float("nan")
    res[k] = (d, f, r, tot)
    print(f"{k}\t{d:.1f}\t{f:.1f}\t{r:.3f}" + (f"\tautosomal_total={tot:.4g}" if tot else ""))
pc = [res[k][2] for k in res if k.startswith("plotted_H2AK119ubCtrl")]
pm = [res[k][2] for k in res if k.startswith("plotted_H2AK119ubMut")]
print(f"\nplotted H2AK119ub (bigWig scale): ctrl ratios {np.round(pc,3).tolist()} range {min(pc):.3f}-{max(pc):.3f}; mut {np.round(pm,3).tolist()} range {min(pm):.3f}-{max(pm):.3f}")
print(f"plotted H2AK119ub mean mut/ctrl ratio-of-ratios = {np.mean(pm)/np.mean(pc):.3f}")
rr = res["IgG_mut"][2] / res["IgG_ctrl"][2]
print(f"IgG mut/ctrl ratio-of-ratios = {rr:.3f}")
# Pair-equivalent counts: signal per concordant pair estimated from the ctrl track total and the Bowtie2 log of
# 221121 index 47 (7.46 M concordant pairs, per the auditor; read-depth scaling unknown, so this is only an order of magnitude).
spp = res["IgG_ctrl"][3] / 7.46e6
dm, fm = res["IgG_mut"][0] / spp, res["IgG_mut"][1] / spp
dc, fc = res["IgG_ctrl"][0] / spp, res["IgG_ctrl"][1] / spp
print(f"signal per pair ~{spp:.0f}; pair-equivalents ctrl deleted {dc:.1f} flank {fc:.1f}; mut deleted {dm:.1f} flank {fm:.1f}")
# Under a Bap1 f/f;Math1-Cre donor the mut deleted:flank odds should be ~ IgG ctrl odds x (H2AK119ub mut/ctrl density ratio)
p_ctrl = dc / (dc + fc); odds_mut_expected = (dc / fc) * (np.mean(pm) / np.mean(pc)); p_mut_exp = odds_mut_expected / (1 + odds_mut_expected)
n = int(round(dm + fm)); k = int(round(dm))
print(f"observed mut deleted fraction {k}/{n} = {k/n:.3f}; ctrl IgG fraction {p_ctrl:.3f}; expected under deletion {p_mut_exp:.3f}; "
      f"P(X>={k} | deletion model) = {binom.sf(k-1, n, p_mut_exp):.2e}")
