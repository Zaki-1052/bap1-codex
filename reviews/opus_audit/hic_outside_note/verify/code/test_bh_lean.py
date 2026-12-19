# verify/code/test_bh_lean.py: the memory-lean bh_count equals the original implementation (incl. ties, p=1, K shift)
import numpy as np
QCUT = 1e-3
def old(p_inter, NBH, extra_p=None, K=0):
    allp = p_inter if extra_p is None else np.concatenate([p_inter, extra_p])
    order = np.argsort(allp, kind="stable"); sp = allp[order]
    rank = np.arange(1, len(sp) + 1, dtype=np.float64) + K
    bh = np.minimum(sp * NBH / rank, 1.0); bh[sp >= 1.0] = 1.0
    q_sorted = np.maximum.accumulate(bh); q = np.empty_like(q_sorted); q[order] = q_sorted
    return q[: len(p_inter)] < QCUT
def new(p_inter, NBH, extra_p=None, K=0, chunk=7):
    allp = p_inter if extra_p is None else np.concatenate([p_inter, extra_p])
    order = np.argsort(allp, kind="stable"); sp = allp[order]; n = len(sp)
    for lo in range(0, n, chunk):
        hi = min(n, lo + chunk); ch = sp[lo:hi]; one = ch >= 1.0
        ch *= NBH; ch /= (np.arange(lo + 1, hi + 1, dtype=np.float64) + K); np.minimum(ch, 1.0, out=ch); ch[one] = 1.0
    np.maximum.accumulate(sp, out=sp); k = int((sp < QCUT).sum())
    called = np.zeros(n, bool); called[order[:k]] = True
    return called[: len(p_inter)]
rng = np.random.default_rng(1); bad = 0
for t in range(300):
    n = rng.integers(5, 400)
    p = np.where(rng.random(n) < 0.3, 1.0, 10 ** (-rng.uniform(0, 9, n))); p[rng.random(n) < 0.2] = p[0]
    ex = None if t % 2 else 10 ** (-rng.uniform(0, 9, rng.integers(1, 100)))
    NBH = n * rng.uniform(1, 5); K = int(rng.integers(0, 50)) if t % 3 == 0 else 0
    bad += int((old(p.copy(), NBH, ex, K) != new(p.copy(), NBH, ex, K)).any())
print("mismatching trials:", bad, "of 300")
