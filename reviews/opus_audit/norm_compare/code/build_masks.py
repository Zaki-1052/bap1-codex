# research/reviews/opus_audit/norm_compare/code/build_masks.py
"""Region masks used by several normalization methods, derived only from control-defined class labels.

For each system (adult cerebellum, ESC) and autosome, at 50 bp resolution:
  readable      adult: label != unreadable (lab hard-masked mm10 >=50% non-N, not a gap);
                ESC: 'esc' mask bit clear (full mm10 >=50% non-N, not a gap, not ENCODE blacklist)
  core          control peak classes: ub_other, active, bivalent, me3_only
  far100        readable quiet bins (quiet_inter / quiet_genic) more than 100 kb from any core bin
  far100_nodb   adult only: far100 and more than 10 kb from any adult DiffBind-tested H2AK119ub full peak
At 10 kb resolution:
  peakfree10k   no core bin and (adult) no DiffBind-tested H2AK119ub peak bin inside the 10 kb bin
At 1 kb resolution:
  rf1k          fraction of readable 50 bp bins
Writes SCRATCH/masks/{system}.npz.
"""
import sys

import numpy as np

from config import BIN, CHROMS, LABELS_ADULT, LABELS_ESC, MASKS


def dilate(core, radius):
    w = radius // BIN
    nb = core.size
    cs = np.concatenate([[0], np.cumsum(core.astype(np.int64))])
    idx = np.arange(nb)
    return (cs[np.clip(idx + w + 1, 0, nb)] - cs[np.clip(idx - w, 0, nb)]) > 0


def block_any(x, k):
    n = (x.size + k - 1) // k
    pad = np.zeros(n * k, dtype=bool)
    pad[:x.size] = x
    return pad.reshape(n, k).any(axis=1)


def block_mean(x, k):
    n = (x.size + k - 1) // k
    pad = np.zeros(n * k, dtype=np.float32)
    pad[:x.size] = x
    return pad.reshape(n, k).mean(axis=1)


def build(system):
    z = np.load(LABELS_ADULT if system == "adult" else LABELS_ESC)
    out = {}
    summary = []
    for c in CHROMS:
        lab = z[f"lab_{c}"]
        if system == "adult":
            readable = lab != 7
            ovl = z[f"ovl_{c}"] != 0
        else:
            readable = (z[f"mask_{c}"] & 1) == 0
            ovl = np.zeros(lab.size, dtype=bool)
        core = np.isin(lab, [3, 4, 5, 6]) & (lab != 7)
        quiet = np.isin(lab, [0, 1]) & readable
        far = quiet & ~dilate(core, 100_000)
        far_nodb = far & ~dilate(ovl, 10_000)
        pf = ~block_any(core | ovl, 10_000 // BIN)
        out[f"readable_{c}"] = readable
        out[f"far100_{c}"] = far
        out[f"far100_nodb_{c}"] = far_nodb
        out[f"peakfree10k_{c}"] = pf
        out[f"rf1k_{c}"] = block_mean(readable.astype(np.float32), 1000 // BIN)
        summary.append((c, int(readable.sum()), int(far.sum()), int(far_nodb.sum()), int(pf.sum()), pf.size))
    MASKS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(MASKS / f"{system}.npz", **out)
    tot = np.array([s[1:] for s in summary]).sum(axis=0)
    print(f"{system}: readable {tot[0] * BIN / 1e6:.1f} Mb; far100 {tot[1] * BIN / 1e6:.1f} Mb; "
          f"far100_nodb {tot[2] * BIN / 1e6:.1f} Mb; peak-free 10 kb bins {tot[3]} of {tot[4]}", flush=True)


if __name__ == "__main__":
    for s in sys.argv[1:]:
        build(s)
