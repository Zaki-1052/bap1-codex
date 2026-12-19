# research/reviews/opus_audit/rederive_me3_compartment/verify/vcount.py
"""Count unique MAPQ>=30 autosomal fragments per library on the verifier's labels (vlabels.npz).

Unique: MAPQ >= 30, then exact duplicates of (ch, left, span) removed with np.unique on a packed
uint64 key. Midpoint = left + span // 2 (0-based); bin = midpoint // 50 (clipped to the last bin).
Outputs per library (npz):
  ka[cls*4+ovl]                         bin-level class x overlay counts (part a)
  kb_u[(cls*6+dist)*6+qu], kb_t[...qt]  class x distance x PC1 quintile counts (part b)
  ex[0..4]  exact-midpoint (part a): 0 readable total, 1 active∩up, 2 active∩down, 3 active∩inv,
            4 active∩none, where active = midpoint inside (ac ∪ k4 ∪ atac) and not inside me3 peaks.
Usage: python vcount.py LABELS.npz OUTDIR name=path [name=path ...]
"""
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

BIN = 50
CH = [f"chr{i}" for i in range(1, 20)]


def inside(iv, pos):
    """True where pos lies inside one of the merged, sorted half-open intervals iv (n x 2)."""
    if len(iv) == 0:
        return np.zeros(pos.size, bool)
    j = np.searchsorted(iv[:, 0], pos, side="right") - 1
    jj = np.clip(j, 0, len(iv) - 1)
    return (j >= 0) & (pos < iv[jj, 1])


def main(labfile, outdir, specs):
    z = np.load(labfile)
    lab = {c: {k: z[f"{k}__{c}"] for k in ["cls", "ovl", "dist", "qu", "qt", "iv_ac", "iv_k4", "iv_atac", "iv_me3",
                                             "iv_up", "iv_down", "iv_invariant"]} for c in CH}
    Path(outdir).mkdir(parents=True, exist_ok=True)
    for spec in specs:
        name, path = spec.split("=", 1)
        if not name:
            raise SystemExit(f"empty library name in spec {spec!r}")
        t = pq.read_table(path, columns=["ch", "left", "span", "mapq"])
        ch = t.column("ch").to_numpy().astype(np.uint64)
        left = t.column("left").to_numpy().astype(np.uint64)
        span = t.column("span").to_numpy().astype(np.uint64)
        mq = t.column("mapq").to_numpy()
        n_rows = ch.size
        keep = (mq >= 30) & (ch >= 1) & (ch <= 19)
        key = np.unique((ch[keep] << np.uint64(48)) | (left[keep] << np.uint64(16)) | span[keep])
        ch = (key >> np.uint64(48)).astype(np.int64)
        left = ((key >> np.uint64(16)) & np.uint64(0xFFFFFFFF)).astype(np.int64)
        span = (key & np.uint64(0xFFFF)).astype(np.int64)
        mid = left + span // 2
        ka = np.zeros(20, np.int64)
        kbu = np.zeros(180, np.int64)
        kbt = np.zeros(180, np.int64)
        ex = np.zeros(5, np.int64)
        order = np.argsort(ch, kind="stable")
        ch, mid = ch[order], mid[order]
        bounds = np.searchsorted(ch, np.arange(1, 21))
        for i, c in enumerate(CH):
            m = mid[bounds[i]:bounds[i + 1]]
            L = lab[c]
            b = np.minimum(m // BIN, L["cls"].size - 1)
            cls = L["cls"][b].astype(np.int64)
            ka += np.bincount(cls * 4 + L["ovl"][b], minlength=20)
            base = (cls * 6 + L["dist"][b]) * 6
            kbu += np.bincount(base + L["qu"][b], minlength=180)
            kbt += np.bincount(base + L["qt"][b], minlength=180)
            r = cls != 4
            mr = m[r]
            act = (inside(L["iv_ac"], mr) | inside(L["iv_k4"], mr) | inside(L["iv_atac"], mr)) & ~inside(L["iv_me3"], mr)
            o = np.zeros(mr.size, np.int64)
            o[inside(L["iv_invariant"], mr)] = 3
            o[inside(L["iv_down"], mr)] = 2
            o[inside(L["iv_up"], mr)] = 1
            ex[0] += mr.size
            for code, slot in [(1, 1), (2, 2), (3, 3), (0, 4)]:
                ex[slot] += int((act & (o == code)).sum())
        np.savez(Path(outdir) / f"{name}.npz", ka=ka, kbu=kbu, kbt=kbt, ex=ex, n_rows=n_rows, n_unique=key.size)
        print(datetime.now(timezone.utc).isoformat(), name, path, "rows", n_rows, "unique_mapq30", key.size,
              "readable", int(ex[0]), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
