# research/reviews/opus_audit/hic_outside_note/verify/code/v2_fithic_from_cooler.py
"""Independent re-derivation of the 100 kb FitHiC2 trans calls (Fig 7 / S9D-F) from the merged cooler
pixels, NOT from the FitHiC2 significance file or the auditor's bias tables.

Steps (one timepoint x condition):
 1. Read all autosomal pixels of the merged 100 kb cooler with h5py. Check nnz and sums against FitHiC.fithic.log.
 2. As run: bias written = 1/ICE weight (1.0 if NaN). FitHiC2 v2.0.8 discards every bias outside [0.5, 2]
    (-> -1), so an inter pair of two finite-weight bins has prior interChrProb * (-1)(-1) = interChrProb.
    p = bdtrc(count-1, observedInterAllSum, interChrProb). Intra p = 1 (both biases -1 -> p = 1).
    q = FitHiC2 running-max BH, n = observedInterAllCount + possibleIntraInRangeCount.
 3. Normalized bias b = (1/w)/mean(1/w over finite autosomal bins), bounds [lo, hi]. Inter p with b1*b2.
    Out-of-bound handling follows FitHiC2: both out -> product +1 (uncorrected); one out -> negative prior
    (NaN in FitHiC2) -> treated as p = 1 here.
 4. Intra-rank probe: q with ranks shifted by K (K hypothetical intra p-values smaller than every inter p).
 5. Approximate corrected -x All rerun: intra p from FitHiC2's own pass-1 probability table
    (UnivariateSpline s=min(y)^2, isotonic decreasing, bisect_left lookup, as in fit_Spline) times b1*b2,
    bdtrc(count-1, observedIntraInRangeSum, prior); combined BH with inter p.
Counts: genome-wide inter calls q<1e-3 and calls among trans_v2 anchor pairs (both bins in anchors_100kb.bed).
Usage: python v2_fithic_from_cooler.py <adult|P13> <ctrl|mut> <outdir>
"""
import bisect, re, sys, time
import h5py, numpy as np, pandas as pd
from scipy.special import bdtrc
from scipy.interpolate import UnivariateSpline
from sklearn.isotonic import IsotonicRegression

TP, COND, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
# optional 4th arg 'fast': K sweep limited to K=0 (used for adult mut and P13 runs)
KLIST = [0] if (len(sys.argv) > 4 and sys.argv[4] == 'fast') else [0, 100_000, 1_000_000, 5_000_000, 15_000_000]
R = 100_000; QCUT = 1e-3
AUTOS = [f"chr{i}" for i in range(1, 20)]
EXP = "/data2/rs_256/hic/cool/exploratory/polycomb_loops_development"
SUB = {"adult": "fithic_trans", "P13": "fithic_trans_P13"}[TP]
COOL = f"/data2/rs_256/hic/cool/cooltools/mark_saddle/{TP}/data/coolers/{COND}_100kb.cool"
LOG = f"{EXP}/{SUB}/{COND}_100_out/FitHiC.fithic.log"
PASS1 = f"{EXP}/{SUB}/{COND}_100_out/FitHiC.fithic_pass1.res100000.txt"
ANCH = f"/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/trans_v2/{TP}/anchors_100kb.bed"
LAB = f"/data2/rs_256/hic/cool/paper/Figure7_ring1b/results/trans_v2/{TP}/{COND}_100_sig_anchor_trans.csv"
t0 = time.time()
def log(m): print(f"[{time.time()-t0:6.0f}s] {m}", flush=True)

txt = open(LOG).read()
g = lambda pat: re.search(pat, txt).group(1)
n_inter = int(g(r"Observed, Inter-chr all: pairs= (\d+)")); s_inter = int(g(r"Observed, Inter-chr all: pairs= \d+\s+totalCount= (\d+)"))
n_intra = int(g(r"Observed, Intra-chr in range: pairs= (\d+)")); s_intra = int(g(r"Observed, Intra-chr in range: pairs= \d+\s+totalCount= (\d+)"))
poss_intra = int(g(r"Possible, Intra-chr in range: pairs= (\d+)")); pi = float(g(r"Interchromosomal probability is ([0-9.e+-]+)"))
NBH = n_inter + poss_intra
log(f"{TP} {COND} log: inter {n_inter}/{s_inter} intra {n_intra}/{s_intra} possIntra {poss_intra} pi {pi:.6e} BH n {NBH}")

f = h5py.File(COOL, "r")
chroms = f["chroms/name"][:].astype(str)
bchrom = chroms[f["bins/chrom"][:]]; bstart = f["bins/start"][:]; w = f["bins/weight"][:]
auto = np.isin(bchrom, AUTOS)
nnz = f["pixels/bin1_id"].shape[0]
I1, I2, IC, A1, A2, AC = [], [], [], [], [], []
for lo in range(0, nnz, 25_000_000):
    b1 = f["pixels/bin1_id"][lo:lo+25_000_000]; b2 = f["pixels/bin2_id"][lo:lo+25_000_000]; c = f["pixels/count"][lo:lo+25_000_000]
    k = auto[b1] & auto[b2]; b1, b2, c = b1[k], b2[k], c[k]
    tr = bchrom[b1] != bchrom[b2]
    I1.append(b1[tr].astype(np.int32)); I2.append(b2[tr].astype(np.int32)); IC.append(c[tr].astype(np.int64))
    A1.append(b1[~tr].astype(np.int32)); A2.append(b2[~tr].astype(np.int32)); AC.append(c[~tr].astype(np.int64))
i1, i2, ic = np.concatenate(I1), np.concatenate(I2), np.concatenate(IC); del I1, I2, IC
a1, a2, ac = np.concatenate(A1), np.concatenate(A2), np.concatenate(AC); del A1, A2, AC
log(f"cooler autosomal: inter nnz {len(ic)} sum {ic.sum()} | intra nnz {len(ac)} sum {ac.sum()}")
assert len(ic) == n_inter and ic.sum() == s_inter, "inter totals differ from FitHiC log"
assert len(ac) == n_intra and ac.sum() == s_intra, "intra totals differ from FitHiC log"

fin = np.isfinite(w) & (w > 0)
# tested inter pairs: FitHiC2 writes significances only for pairs between mappable fragments (finite weight)
both_fin = fin[i1] & fin[i2]
log(f"inter pairs with both bins finite weight: {both_fin.sum()} (auditor's significance-file count adult ctrl 121,254,047)")

an = pd.read_csv(ANCH, sep="\t", header=None, names=["c", "s", "e"])
akey = set(zip(an.c, an.s // R))
binkey_anchor = np.array([(c, s // R) in akey for c, s in zip(bchrom, bstart)])
is_anchor_pair = binkey_anchor[i1] & binkey_anchor[i2]
log(f"anchor bins {binkey_anchor.sum()} of {len(akey)} keys; observed anchor inter pairs {is_anchor_pair.sum()} (tested {(is_anchor_pair & both_fin).sum()})")

def bh_count(p_inter, extra_p=None, K=0):
    """FitHiC2 running-max BH over inter p (+ optional extra p's). Returns boolean q<QCUT for inter pairs."""
    # memory-lean (added after the first P13 run reached 13.7 GB): chunked in-place BH; same arithmetic as before
    allp = p_inter if extra_p is None else np.concatenate([p_inter, extra_p])
    order = np.argsort(allp, kind="stable")
    sp = allp[order]
    if extra_p is not None: del allp
    n = len(sp)
    for lo in range(0, n, 20_000_000):
        hi = min(n, lo + 20_000_000)
        ch = sp[lo:hi]; one = ch >= 1.0
        ch *= NBH; ch /= (np.arange(lo + 1, hi + 1, dtype=np.float64) + K)
        np.minimum(ch, 1.0, out=ch); ch[one] = 1.0
    np.maximum.accumulate(sp, out=sp)
    k = int((sp < QCUT).sum())  # q is non-decreasing in sorted order, so calls are a prefix
    del sp
    called = np.zeros(n, bool); called[order[:k]] = True
    return called[: len(p_inter)]

res = []
# --- as run -----------------------------------------------------------------------------------
p_asrun = np.ones(len(ic))
p_asrun[both_fin] = bdtrc(ic[both_fin] - 1, s_inter, pi)
sig = bh_count(p_asrun)
lab = pd.read_csv(LAB)
res.append(dict(model="as_run", bounds="[0.5,2]", K=0, genome_inter_calls=int(sig.sum()), anchor_calls=int((sig & is_anchor_pair).sum()),
                lab_anchor_calls=len(lab), min_count_called=int(ic[sig].min())))
log(f"as run: genome inter calls {sig.sum()}, anchor calls {(sig & is_anchor_pair).sum()} (lab {len(lab)}); min count called {ic[sig].min()}")
asrun_anchor = sig & is_anchor_pair
p_asrun_anchor = p_asrun[asrun_anchor]; del p_asrun, sig

# --- normalized bias ---------------------------------------------------------------------------
bw = np.full(len(w), np.nan); bw[fin] = 1.0 / w[fin]
mean_b = np.nanmean(bw[fin & auto]); bn = bw / mean_b
for lo_, hi_ in ([(0.5, 2.0)] if (len(sys.argv) > 4 and sys.argv[4] == 'fast') else [(0.5, 2.0), (0.1, 10.0)]):  # 'fast': [0.5,2] only
    inb = fin & (bn >= lo_) & (bn <= hi_)
    bb = np.where(inb, bn, -1.0)
    prod = bb[i1] * bb[i2]
    p = np.ones(len(ic))
    ok = both_fin & (prod > 0)
    p[ok] = bdtrc(ic[ok] - 1, s_inter, pi * prod[ok])
    nout = int((fin & auto & ~inb).sum())
    for K in KLIST:
        s = bh_count(p, K=K)
        res.append(dict(model="normalized_bias", bounds=f"[{lo_},{hi_}]", K=K, genome_inter_calls=int(s.sum()),
                        anchor_calls=int((s & is_anchor_pair).sum()), lab_anchor_calls=len(lab),
                        anchor_retained=int((s & asrun_anchor).sum()), anchor_new=int((s & is_anchor_pair & ~asrun_anchor).sum()),
                        bins_out_of_bounds=nout, mixed_sign_pairs_set_p1=int((both_fin & (prod < 0)).sum())))
        log(f"normalized {lo_}-{hi_} K={K}: genome {s.sum()} anchor {(s & is_anchor_pair).sum()} retained {(s & asrun_anchor).sum()} out-of-bound bins {nout}")
    if (lo_, hi_) == (0.5, 2.0):
        p_norm = p.copy(); bb_norm = bb
        lost = asrun_anchor & ~bh_count(p)
        log(f"lost anchor pairs {lost.sum()}; of which touching an out-of-bound bin: {(lost & ~(bb[i1] > 0) | lost & ~(bb[i2] > 0)).sum()}")
        d = pd.DataFrame(dict(b1=i1[asrun_anchor], b2=i2[asrun_anchor], count=ic[asrun_anchor], bias_prod=prod[asrun_anchor],
                              p_asrun=p_asrun_anchor, p_norm=p[asrun_anchor], lost=lost[asrun_anchor]))
        d.to_csv(f"{OUT}/v2_{TP}_{COND}_asrun_anchor_calls.tsv.gz", sep="\t", index=False)
    del p, prod, ok

# --- approximate corrected -x All rerun: intra p from FitHiC2's spline ------------------------
tab = pd.read_csv(PASS1, sep="\t")
x = tab.avgGenomicDist.to_numpy(float); y = tab.contactProbability.to_numpy(float)
ius = UnivariateSpline(x, y, s=min(y) ** 2)
dist = np.abs(bstart[a2] - bstart[a1]).astype(np.int64)  # FitHiC distance between midpoints = start difference
udist = np.unique(dist)
splineX = udist[(udist >= x.min()) & (udist <= x.max())].astype(float)
splineY = IsotonicRegression(increasing=False).fit_transform(splineX, ius(splineX))
idx = np.minimum(np.searchsorted(splineX, np.clip(dist, x.min(), x.max()), side="left"), len(splineX) - 1)
prior_intra = splineY[idx]
pb = bb_norm[a1] * bb_norm[a2]
okI = fin[a1] & fin[a2] & (bb_norm[a1] > 0) & (bb_norm[a2] > 0)
p_intra = np.ones(len(ac))
p_intra[okI] = bdtrc(ac[okI] - 1, s_intra, prior_intra[okI] * pb[okI])
thr_inter = float(p_norm[bh_count(p_norm)].max())  # largest called inter p (same value as before, without a full sort)
log(f"intra tested {okI.sum()}; intra p < inter call threshold ({thr_inter:.3e}): {(p_intra < thr_inter).sum()}; intra p<1e-6 {(p_intra<1e-6).sum()}")
s = bh_count(p_norm, extra_p=p_intra)
res.append(dict(model="normalized_bias_plus_intra_spline", bounds="[0.5,2]", K=-1, genome_inter_calls=int(s.sum()),
                anchor_calls=int((s & is_anchor_pair).sum()), lab_anchor_calls=len(lab),
                anchor_retained=int((s & asrun_anchor).sum()), anchor_new=int((s & is_anchor_pair & ~asrun_anchor).sum()),
                intra_below_inter_threshold=int((p_intra < thr_inter).sum())))
log(f"normalized + intra spline: genome {s.sum()} anchor {(s & is_anchor_pair).sum()} retained {(s & asrun_anchor).sum()}")
# same, but as-run biases for inter (i.e. what the as-run would give if intra had been tested with corrected biases): not meaningful; skipped
out = pd.DataFrame(res); out.insert(0, "cond", COND); out.insert(0, "tp", TP)
out.to_csv(f"{OUT}/v2_{TP}_{COND}_counts.tsv", sep="\t", index=False)
log("done")
