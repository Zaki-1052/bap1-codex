# research/reviews/opus_audit/astra_trans/verify/code/accumulate.py
"""Independent verifier pass over the 12 lab 100 kb Hi-C coolers (unit astra_trans).

Written from the estimand text in investigations/nuclear/trans.md (Methods) only.
Does not import or read the auditor's code or Astra's contact_effects.py / network.py.

Per library, one chunked h5py pass over the pixel table accumulates, for raw counts
and for ICE-balanced counts (count * w_i * w_j, multiplicative weights):
  * R[i, b]: trans total of bin i with valid bins on chromosome b (valid = common mask)
  * T[a, b]: chromosome-pair trans totals over valid bins
  * O for the enhancer panel, the gene panel and enhancer x gene (ordered pairs)
  * P[i, b]: sum_j in b of f_j C_ij (panel-weighted partner contacts) for a variant
and diagnostics on raw counts: total, cis/trans (all autosomal; masked), chrY-touching
contacts, per-bin coverage (for the chrX ratio).

Usage: python -I accumulate.py OUT_DIR LIB [LIB ...]   (LIB like P13/ctrl_M1)
Mask construction (also written to OUT_DIR/mask.npz on first call):
  autosomal, full-length 100 kb bins, finite weight within fivefold of each library's
  autosomal median weight, intersected across all 12 libraries, then excluding bins
  overlapping the merged lab blacklist or the Math1-Cre artifact regions (any bp overlap).
"""
import os
import sys
import time
import numpy as np
import h5py
import openpyxl

COOL = "/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb/{}.100kb.cool"
LIBS = [f"{age}/{g}_M{k}" for age in ("P13", "adult") for g in ("ctrl", "mut") for k in (1, 2, 3)]
BLACKLISTS = [
    "/data2/codex/repos/mariner_hi-c/abc/reference/mm10_merged_blacklist.bed",
    "/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",
]
ENH_XLSX = ("/data2/codex/work/downloads/nuclear/41556_2026_2043_MOESM4_ESM.xlsx", "Fig. 4e")
GENE_XLSX = ("/data2/codex/work/downloads/nuclear/41556_2026_2043_MOESM5_ESM.xlsx", "Extended Data Fig. 7e")
AUTOS = [f"chr{i}" for i in range(1, 20)]
BIN = 100000
STEP = 8_000_000


def log(msg):
    print(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), msg, flush=True)


def read_bins(path):
    with h5py.File(path, "r", locking=False) as f:
        names = [x.decode() for x in f["chroms/name"][:]]
        chrom = f["bins/chrom"][:]
        start = f["bins/start"][:]
        end = f["bins/end"][:]
        w = f["bins/weight"][:]
        attrs = dict(f["bins/weight"].attrs)
    if attrs.get("divisive_weights", False):
        raise SystemExit(f"divisive weights in {path}; balanced = count / (w_i w_j) not handled")
    return names, chrom, start, end, w


def read_windows(xlsx, sheet):
    """Left coordinate block (columns B-D) starting at the first row whose B value is a chrom."""
    wb = openpyxl.load_workbook(xlsx, read_only=True)
    rows = []
    for r in wb[sheet].iter_rows(values_only=True):
        if isinstance(r[1], str) and r[1].startswith("chr") and isinstance(r[2], (int, float)):
            rows.append((r[1], int(r[2]), int(r[3])))
            # right block must repeat the left block where present
            if len(r) > 13 and r[11] is not None:
                if (r[11], int(r[12]), int(r[13])) != rows[-1]:
                    raise SystemExit(f"left/right block mismatch in {sheet}: {r}")
    return rows


def bin_fraction(windows, names, chrom, start, end):
    """Fraction of each bin covered by the union of windows."""
    frac = np.zeros(len(chrom))
    by_chrom = {}
    for c, s, e in windows:
        by_chrom.setdefault(c, []).append((s, e))
    for c, iv in by_chrom.items():
        iv.sort()
        merged = []
        for s, e in iv:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        cid = names.index(c)
        idx = np.where(chrom == cid)[0]
        for s, e in merged:
            sel = idx[(start[idx] < e) & (end[idx] > s)]
            ov = np.minimum(end[sel], e) - np.maximum(start[sel], s)
            frac[sel] += ov / BIN
    return frac


def blacklist_hit(names, chrom, start, end):
    hit = np.zeros(len(chrom), bool)
    for path in BLACKLISTS:
        for line in open(path):
            p = line.split("\t")
            if p[0] not in names:
                continue
            cid = names.index(p[0])
            s, e = int(p[1]), int(p[2])
            hit |= (chrom == cid) & (start < e) & (end > s)
    return hit


def build_mask(out):
    ref = None
    keep = None
    per_lib = {}
    for lib in LIBS:
        names, chrom, start, end, w = read_bins(COOL.format(lib))
        if ref is None:
            ref = (names, chrom, start, end)
        else:
            if names != ref[0] or not (np.array_equal(chrom, ref[1]) and np.array_equal(start, ref[2]) and np.array_equal(end, ref[3])):
                raise SystemExit(f"bin table differs in {lib}")
        auto = np.isin(np.array(names)[chrom], AUTOS)
        full = (end - start) == BIN
        base = auto & full & np.isfinite(w)
        med = np.median(w[base])
        ok = base & (w >= med / 5) & (w <= med * 5)
        per_lib[lib] = int(ok.sum())
        keep = ok if keep is None else keep & ok
    names, chrom, start, end = ref
    bl = blacklist_hit(names, chrom, start, end)
    mask = keep & ~bl
    enh = bin_fraction(read_windows(*ENH_XLSX), names, chrom, start, end)
    gene = bin_fraction(read_windows(*GENE_XLSX), names, chrom, start, end)
    np.savez(os.path.join(out, "mask.npz"), mask=mask, chrom=chrom, start=start, end=end,
             names=np.array(names), enh=enh, gene=gene, keep=keep, bl=bl)
    log(f"per-library pass counts {per_lib}")
    log(f"intersection {int(keep.sum())} ; minus blacklist {int(mask.sum())}")
    for nm, fr in (("enh", enh), ("gene", gene)):
        t = fr > 0
        u = t & mask
        log(f"{nm}: touched bins {int(t.sum())} usable {int(u.sum())} usable Mb {fr[u].sum()*BIN/1e6:.4f} total Mb {fr.sum()*BIN/1e6:.4f}")
    log(f"enh/gene usable bins shared: {int(((enh > 0) & (gene > 0) & mask).sum())}")


def accumulate(lib, out, m):
    mask, chrom, names = m["mask"], m["chrom"], list(m["names"])
    enh, gene = m["enh"] * mask, m["gene"] * mask
    nb, nc = len(chrom), len(names)
    _, _, _, _, w = read_bins(COOL.format(lib))
    wv = np.where(mask, w, 0.0)
    isauto = np.isin(np.array(names), AUTOS)
    y = names.index("chrY")
    acc = {}
    for s in ("raw", "bal"):
        acc[s] = dict(R=np.zeros(nb * nc), T=np.zeros(nc * nc), Pe=np.zeros(nb * nc),
                      O_enh=0.0, O_gene=0.0, O_cross=0.0, vcis=0.0, vtrans=0.0)
    cov = np.zeros(nb)
    diag = dict(total=0.0, cis_auto=0.0, trans_auto=0.0, y_touch=0.0, npix=0)
    path = COOL.format(lib)
    with h5py.File(path, "r", locking=False) as f:
        n = f["pixels/count"].shape[0]
        for s0 in range(0, n, STEP):
            b1 = f["pixels/bin1_id"][s0:s0 + STEP]
            b2 = f["pixels/bin2_id"][s0:s0 + STEP]
            c = f["pixels/count"][s0:s0 + STEP].astype(np.float64)
            if np.any(b1 > b2):
                raise SystemExit("pixel table not upper triangular")
            c1, c2 = chrom[b1], chrom[b2]
            diag["npix"] += len(c)
            diag["total"] += c.sum()
            cov += np.bincount(b1, c, nb) + np.bincount(b2, c * (b1 != b2), nb)
            a = isauto[c1] & isauto[c2]
            tr = c1 != c2
            diag["cis_auto"] += c[a & ~tr].sum()
            diag["trans_auto"] += c[a & tr].sum()
            diag["y_touch"] += c[(c1 == y) | (c2 == y)].sum()
            v = mask[b1] & mask[b2]
            vt = v & tr
            vc = v & ~tr
            B1, B2, C1, C2 = b1[vt], b2[vt], c1[vt], c2[vt]
            for sc in ("raw", "bal"):
                val = c[vt] if sc == "raw" else c[vt] * wv[B1] * wv[B2]
                A = acc[sc]
                A["vtrans"] += val.sum()
                A["vcis"] += (c[vc] if sc == "raw" else c[vc] * wv[b1[vc]] * wv[b2[vc]]).sum()
                A["T"] += np.bincount(C1 * nc + C2, val, nc * nc)
                A["R"] += np.bincount(B1 * nc + C2, val, nb * nc) + np.bincount(B2 * nc + C1, val, nb * nc)
                A["Pe"] += np.bincount(B1 * nc + C2, enh[B2] * val, nb * nc) + np.bincount(B2 * nc + C1, enh[B1] * val, nb * nc)
                A["O_enh"] += 2 * np.sum(enh[B1] * enh[B2] * val)
                A["O_gene"] += 2 * np.sum(gene[B1] * gene[B2] * val)
                A["O_cross"] += np.sum((enh[B1] * gene[B2] + gene[B1] * enh[B2]) * val)
    res = {"cov": cov}
    for k, v in diag.items():
        res[k] = v
    for sc in ("raw", "bal"):
        for k, v in acc[sc].items():
            res[f"{sc}_{k}"] = v.reshape(nb, nc) if k in ("R", "Pe") else (v.reshape(nc, nc) if k == "T" else v)
    np.savez(os.path.join(out, lib.replace("/", "_") + ".npz"), **res)
    log(f"{lib}: pixels {diag['npix']} total {diag['total']:.0f} raw O_enh {res['raw_O_enh']:.2f} bal O_enh {res['bal_O_enh']:.6g}")


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    mp = os.path.join(out, "mask.npz")
    if not os.path.exists(mp):
        build_mask(out)
    m = np.load(mp, allow_pickle=False)
    for lib in sys.argv[2:]:
        if lib not in LIBS:
            raise SystemExit(f"unknown library {lib}")
        accumulate(lib, out, m)


if __name__ == "__main__":
    main()
