# research/reviews/opus_audit/hic_outside_note/code/fithic_bias_recompute.py
"""Re-derive the FitHiC2 100 kb trans p- and q-values behind Fig 7C/7E/7H and the S9 genotype panels,
first exactly as run (validation), then with the ICE bias vector normalized to mean 1 as FitHiC2 expects.

Why: the lab's `fithic_trans.py` wrote bias = 1/ICE-weight (median ~286) and ran FitHiC2 with its default
bias bounds [0.5, 2]. FitHiC2's log says 23,512 of 24,639 loci were discarded. For an inter-chromosomal pair
whose two loci were both discarded, FitHiC2 sets bias = -1 for each, and the prior becomes
interChrProb * (-1) * (-1) = interChrProb, i.e. no bias correction at all (fithic.py lines 1097-1101).

This script streams the as-run significance file (every observed pair, with its count, p, q and the bias values
FitHiC2 actually used), and for every inter-chromosomal pair computes
  p_asrun_re = bdtrc(k-1, N_inter, interChrProb * bias1 * bias2)      (as run; validation against the file)
  p_corr     = bdtrc(k-1, N_inter, interChrProb * b1 * b2)            (b = (1/w) / mean(1/w), in [0.5, 2])
Pairs touching a bin with NaN ICE weight or a normalized bias outside [0.5, 2] get p_corr = 1 (not tested).
q-values use FitHiC2's own BH variant (myStats.benjamini_hochberg_correction: running max of p*n/rank),
with n = observedInterAllCount + possibleIntraInRangeCount (the -x All scheme used) and, as a second scheme,
n = observedInterAllCount over inter pairs only (the -x interOnly scheme).

Inputs (read-only): FitHiC2 significance files, bias files and logs under
/data2/rs_256/hic/cool/exploratory/polycomb_loops_development/fithic_trans{,_P13}/; trans_v2 anchors.
Usage: python fithic_bias_recompute.py <adult|P13> <ctrl|mut> <outdir>
"""
import gzip
import re
import sys
import time

import numpy as np
import pandas as pd
from scipy.special import bdtrc

TP, COND, OUTDIR = sys.argv[1], sys.argv[2], sys.argv[3]
RES = 100_000
QCUT = 1e-3
EXP = "/data2/rs_256/hic/cool/exploratory/polycomb_loops_development"
SUB = {"adult": "fithic_trans", "P13": "fithic_trans_P13"}[TP]
SIG = f"{EXP}/{SUB}/{COND}_100_out/FitHiC.spline_pass1.res100000.significances.txt.gz"
LOG = f"{EXP}/{SUB}/{COND}_100_out/FitHiC.fithic.log"
BIAS = f"{EXP}/{SUB}/{COND}_100_bias.gz"
ANCH = f"/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/trans_v2/{TP}/anchors_100kb.bed"
AUTOS = [f"chr{i}" for i in range(1, 20)]
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:7.0f}s] {msg}", flush=True)


# --- FitHiC2 run constants from its own log ------------------------------------------------------
txt = open(LOG).read()
obs_inter_pairs = int(re.search(r"Observed, Inter-chr all: pairs= (\d+)", txt).group(1))
obs_inter_sum = int(re.search(r"Observed, Inter-chr all: pairs= \d+\s+totalCount= (\d+)", txt).group(1))
poss_intra_inrange = int(re.search(r"Possible, Intra-chr in range: pairs= (\d+)", txt).group(1))
inter_prob_log = float(re.search(r"Interchromosomal probability is ([0-9.e+-]+)", txt).group(1))
inter_prob = 1.0 / obs_inter_pairs
assert abs(inter_prob - inter_prob_log) / inter_prob_log < 1e-12, (inter_prob, inter_prob_log)
N_ALL = obs_inter_pairs + poss_intra_inrange
log(f"{TP} {COND}: observed inter pairs {obs_inter_pairs}, inter sum {obs_inter_sum}, "
    f"possible intra in range {poss_intra_inrange}, interChrProb {inter_prob:.6e}")

# --- bias vector as written for FitHiC2 (1/w; 1.0 where the ICE weight was NaN) -------------------
bias = pd.read_csv(BIAS, sep="\t", header=None, names=["chrom", "mid", "raw"])
bias = bias[bias.chrom.isin(AUTOS)].reset_index(drop=True)
bias["bin"] = bias.mid // RES
offsets = {}
for c in AUTOS:
    sub = bias[bias.chrom == c]
    assert (sub["bin"].to_numpy() == np.arange(len(sub))).all(), f"bins not contiguous on {c}"
    offsets[c] = sub.index[0]
nbins = len(bias)
raw = bias.raw.to_numpy(float)
nan_weight = raw == 1.0  # the writer used 1.0 only for NaN or non-positive ICE weights
valid_raw = raw[~nan_weight]
b_norm = np.full(nbins, np.nan)
b_norm[~nan_weight] = raw[~nan_weight] / valid_raw.mean()
in_bounds = np.isfinite(b_norm) & (b_norm >= 0.5) & (b_norm <= 2.0)
log(f"bins {nbins}; NaN-weight (bias 1.0 as written) {nan_weight.sum()}; "
    f"as-written in [0.5,2]: {((raw >= 0.5) & (raw <= 2)).sum()}; "
    f"normalized in [0.5,2]: {in_bounds.sum()}; normalized outside: {(~in_bounds & ~nan_weight).sum()}")
pd.DataFrame({"chrom": bias.chrom, "start": bias["bin"] * RES, "raw_bias_written": raw,
              "nan_weight": nan_weight, "bias_normalized": b_norm, "in_bounds": in_bounds}
             ).to_csv(f"{OUTDIR}/bias_{TP}_{COND}.tsv.gz", sep="\t", index=False)

# --- anchors ----------------------------------------------------------------------------------------
an = pd.read_csv(ANCH, sep="\t", header=None, names=["chrom", "start", "end"])
is_anchor = np.zeros(nbins, bool)
for c, s in zip(an.chrom, an.start.astype(int)):
    if c in offsets:
        is_anchor[offsets[c] + s // RES] = True
log(f"anchor bins {is_anchor.sum()} of {len(an)} rows")

# --- stream the significance file ---------------------------------------------------------------------
p_file_all, p_corr_all = [], []
intra_p_lt1 = []
anchor_rows = []
n_inter = 0
max_rel_dev = 0.0
n_compared = 0
n_bad = 0
cols = ["chr1", "fragmentMid1", "chr2", "fragmentMid2", "contactCount", "p-value", "q-value", "bias1", "bias2"]
reader = pd.read_csv(SIG, sep="\t", usecols=cols, chunksize=4_000_000,
                     dtype={"chr1": "category", "chr2": "category", "fragmentMid1": np.int64,
                            "fragmentMid2": np.int64, "contactCount": np.int64, "p-value": np.float64,
                            "q-value": np.float64, "bias1": np.float64, "bias2": np.float64})
for ci, ch in enumerate(reader):
    c1 = ch["chr1"].astype(str).to_numpy()
    c2 = ch["chr2"].astype(str).to_numpy()
    inter = c1 != c2
    pi = ch["p-value"].to_numpy()[~inter]
    intra_p_lt1.append(pi[pi < 1.0])
    if not inter.any():
        continue
    sub = ch[inter]
    c1 = c1[inter]; c2 = c2[inter]
    off1 = pd.Series(c1).map(offsets).to_numpy()
    off2 = pd.Series(c2).map(offsets).to_numpy()
    assert not (pd.isna(off1).any() or pd.isna(off2).any()), "non-autosomal chromosome in significance file"
    off1 = off1.astype(np.int64); off2 = off2.astype(np.int64)
    i1 = off1 + sub["fragmentMid1"].to_numpy() // RES
    i2 = off2 + sub["fragmentMid2"].to_numpy() // RES
    k = sub["contactCount"].to_numpy()
    pf = sub["p-value"].to_numpy()
    beta = sub["bias1"].to_numpy() * sub["bias2"].to_numpy()
    with np.errstate(invalid="ignore"):
        p_re = bdtrc(k - 1, obs_inter_sum, inter_prob * beta)
    # validation: file stores 7 significant digits
    both = np.isfinite(pf) & np.isfinite(p_re) & (pf > 0)
    if both.any():
        rel = np.abs(p_re[both] - pf[both]) / pf[both]
        max_rel_dev = max(max_rel_dev, float(rel.max()))
        n_compared += int(both.sum())
        n_bad += int((rel > 1e-5).sum())
    ok = in_bounds[i1] & in_bounds[i2]
    p_c = np.ones(len(k))
    p_c[ok] = bdtrc(k[ok] - 1, obs_inter_sum, inter_prob * b_norm[i1[ok]] * b_norm[i2[ok]])
    p_file_all.append(pf.astype(np.float64))
    p_corr_all.append(p_c)
    am = is_anchor[i1] & is_anchor[i2]
    if am.any():
        anchor_rows.append(pd.DataFrame({
            "chr1": c1[am], "mid1": sub["fragmentMid1"].to_numpy()[am], "chr2": c2[am],
            "mid2": sub["fragmentMid2"].to_numpy()[am], "bin1": i1[am], "bin2": i2[am], "count": k[am],
            "p_file": pf[am], "q_file": sub["q-value"].to_numpy()[am], "bias1_file": sub["bias1"].to_numpy()[am],
            "bias2_file": sub["bias2"].to_numpy()[am], "p_asrun_re": p_re[am], "p_corr": p_c[am],
            "bnorm1": b_norm[i1[am]], "bnorm2": b_norm[i2[am]]}))
    n_inter += len(k)
    if ci % 5 == 0:
        log(f"chunk {ci}: inter pairs so far {n_inter}")

log(f"inter pairs streamed {n_inter} (log says {obs_inter_pairs}); p re-derivation compared {n_compared}, "
    f"rel dev >1e-5: {n_bad}, max rel dev {max_rel_dev:.2e}")
assert n_inter == obs_inter_pairs, "inter pair count differs from the FitHiC2 log"
p_file = np.concatenate(p_file_all); del p_file_all
p_corr = np.concatenate(p_corr_all); del p_corr_all
intra = np.concatenate(intra_p_lt1)
A = pd.concat(anchor_rows, ignore_index=True)
log(f"intra pairs with p<1 (as run): {len(intra)}; anchor-anchor inter pairs observed: {len(A)}")


def fithic_bh_lookup(p_tested, n_total, query):
    """FitHiC2 myStats.benjamini_hochberg_correction, evaluated for `query` p-values.
    q at sorted position i (1-based) = running max over j<=i of min(p_j * n / j, 1); p == 1 -> 1.
    Ties get the value at their first position. NaN sorts last and gets NaN."""
    s = np.sort(p_tested[np.isfinite(p_tested)])
    ranks = np.arange(1, len(s) + 1, dtype=np.float64)
    bh = np.minimum(s * n_total / ranks, 1.0)
    bh[s == 1.0] = 1.0
    bh = np.maximum.accumulate(bh)
    pos = np.searchsorted(s, query, side="left")
    out = np.full(len(query), np.nan)
    good = np.isfinite(query) & (pos < len(s))
    out[good] = bh[pos[good]]
    return out


# as-run q (validation): BH over all observed pairs (inter file p + intra p<1), n = inter pairs + intra possible
A["q_asrun_re"] = fithic_bh_lookup(np.concatenate([p_file, intra]), N_ALL, A.p_file.to_numpy())
# corrected, -x All scheme (intra kept as run, nearly all p = 1)
A["q_corr_all"] = fithic_bh_lookup(np.concatenate([p_corr, intra]), N_ALL, A.p_corr.to_numpy())
# corrected, -x interOnly scheme
A["q_corr_inter"] = fithic_bh_lookup(p_corr, obs_inter_pairs, A.p_corr.to_numpy())
# genome-wide counts of significant inter pairs under each scheme
s_file = np.sort(p_file[np.isfinite(p_file)])
summary = {"tp": TP, "cond": COND, "inter_pairs": n_inter, "inter_sum": obs_inter_sum,
           "nan_weight_bins": int(nan_weight.sum()), "bins_in_bounds_as_written": int(((raw >= 0.5) & (raw <= 2)).sum()),
           "bins_in_bounds_normalized": int(in_bounds.sum()),
           "p_rederive_compared": n_compared, "p_rederive_reldev_gt_1e-5": n_bad, "p_rederive_max_reldev": max_rel_dev,
           "anchor_pairs_observed": len(A),
           "anchor_sig_file_q<1e-3": int((A.q_file < QCUT).sum()),
           "anchor_sig_asrun_re_q<1e-3": int((A.q_asrun_re < QCUT).sum()),
           "anchor_sig_corr_all_q<1e-3": int((A.q_corr_all < QCUT).sum()),
           "anchor_sig_corr_inter_q<1e-3": int((A.q_corr_inter < QCUT).sum()),
           "anchor_both_file_and_corr_all": int(((A.q_file < QCUT) & (A.q_corr_all < QCUT)).sum()),
           "q_re_vs_file_max_rel_dev_sig": float(np.nanmax(np.abs(A.q_asrun_re - A.q_file)[A.q_file < 0.05]
                                                          / A.q_file[A.q_file < 0.05]))}
# genome-wide numbers of inter pairs below the q cut, as run vs corrected (-x All scheme)
for name, arr in [("asrun", np.concatenate([p_file, intra])), ("corr", np.concatenate([p_corr, intra]))]:
    s = np.sort(arr[np.isfinite(arr)])
    bh = np.maximum.accumulate(np.minimum(s * N_ALL / np.arange(1, len(s) + 1), 1.0))
    summary[f"genome_sig_{name}_q<1e-3"] = int((bh < QCUT).sum())
    summary[f"genome_sig_{name}_q<0.05"] = int((bh < 0.05).sum())
A.to_csv(f"{OUTDIR}/anchor_pairs_{TP}_{COND}.tsv.gz", sep="\t", index=False)
pd.DataFrame([summary]).to_csv(f"{OUTDIR}/summary_{TP}_{COND}.tsv", sep="\t", index=False)
for k_, v_ in summary.items():
    log(f"  {k_}: {v_}")
log("done")
