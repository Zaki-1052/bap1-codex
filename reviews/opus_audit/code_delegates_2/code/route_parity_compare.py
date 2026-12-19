# research/reviews/opus_audit/code_delegates_2/code/route_parity_compare.py
"""Compare class shares and genotype contrasts between the laboratory-BAM route and the realignment route
on the same first N read pairs of P12 H3K27me3 Ctrl1 and Mut1 (outputs of route_parity.sh).

1. Spot identity: for read-1 records (proper pair, MAPQ >= 30, autosomes) present in both BAMs, the fraction with the
   same chromosome and position (a check that lab read names SRRxxx.N refer to record N of the submitter FASTQ).
2. Class shares: Astra pairs-binary fragments -> MAPQ >= 30, dedup on (chrom, left, span), midpoint class from the
   50 bp label array; shares over the seven readable classes; overlays; Hox.
3. log2 mutant/control share ratios by route and their difference.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

W = Path("/data2/codex/work/scratch/opus_audit/code_delegates_2/parity")
OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")
LABELS = "/data2/codex/work/retained/opus/ub_composition/labels_50bp.npz"
FRAG = np.dtype(dict(names=['left', 'span', 'ch', 'mapq', 'fwd_r1'], formats=['<u4', '<u2', 'u1', 'u1', 'u1'],
                     offsets=[0, 4, 6, 7, 8], itemsize=12))
CLS7 = ["quiet_inter", "quiet_genic", "flank", "ub_other", "active", "bivalent", "me3_only"]
HOX = [(6, 52145589, 52270879), (11, 96184315, 96378255), (15, 102911102, 103046851), (2, 74658309, 74775141)]
AUTO = {f"chr{i}" for i in range(1, 20)}


def read1_positions(bam):
    d = {}
    with pysam.AlignmentFile(str(bam), "rb", check_sq=False) as f:
        for r in f:
            if r.flag & 0x904 or not r.is_read1 or not r.is_proper_pair or r.mapping_quality < 30:
                continue
            if r.reference_name in AUTO:
                d[r.query_name] = (r.reference_name, r.reference_start)
    return d


def shares(binfile, lab, ovl):
    f = np.fromfile(binfile, FRAG)
    f = f[f["mapq"] >= 30]
    key = f["ch"].astype(np.int64) << 48 | f["left"].astype(np.int64) << 16 | f["span"].astype(np.int64)
    _, idx = np.unique(key, return_index=True)
    f = f[idx]
    mid = f["left"].astype(np.int64) + f["span"].astype(np.int64) // 2
    cls = np.zeros(8); ov = np.zeros(4); hox = 0
    for c in range(1, 20):
        s = f["ch"] == c
        b = np.minimum(mid[s] // 50, lab[c].size - 1)
        cls += np.bincount(lab[c][b], minlength=8)
        ov += np.bincount(ovl[c][b][lab[c][b] != 7], minlength=4)
        for hc, hs, he in HOX:
            if hc == c:
                hox += int(((mid[s] >= hs) & (mid[s] < he) & (lab[c][b] != 7)).sum())
    tot = cls[:7].sum()
    out = {k: cls[i] / tot for i, k in enumerate(CLS7)}
    out["quiet"] = out["quiet_inter"] + out["quiet_genic"]
    out.update(ov_up=ov[1] / tot, ov_down=ov[2] / tot, hox=hox / tot, n_unique=int(len(f)), readable=int(tot))
    return out


def main():
    z = np.load(LABELS)
    lab = {c: z[f"lab_chr{c}"] for c in range(1, 20)}
    ovl = {c: z[f"ovl_chr{c}"] for c in range(1, 20)}
    rows, ident = [], []
    for name in ["H3K27me3EarlyCtrl1", "H3K27me3EarlyMut1"]:
        a = read1_positions(W / name / "realigned.bam")
        b = read1_positions(W / name / "lab_subset.bam")
        common = set(a) & set(b)
        same = sum(a[q] == b[q] for q in common)
        near = sum(a[q][0] == b[q][0] and abs(a[q][1] - b[q][1]) <= 200 for q in common)
        ident.append(dict(library=name, realigned_read1_q30=len(a), lab_read1_q30=len(b), common=len(common),
                          same_position=same, frac_same=same / max(len(common), 1),
                          same_chrom_within_200bp=near, frac_within_200bp=near / max(len(common), 1)))
        for route, fn in [("realigned_fastp_bt2.5.4", "realigned.bin"), ("lab_trimmomatic_bt2.4.2", "lab.bin")]:
            s = shares(W / name / fn, lab, ovl)
            rows.append(dict(library=name, route=route, **s))
    I = pd.DataFrame(ident)
    S = pd.DataFrame(rows)
    I.to_csv(OUT / "route_parity_identity.tsv", sep="\t", index=False, float_format="%.5g")
    S.to_csv(OUT / "route_parity_shares.tsv", sep="\t", index=False, float_format="%.6g")
    print(I.to_string(index=False))
    print(S.round(5).to_string(index=False))
    keys = CLS7 + ["quiet", "ov_up", "ov_down", "hox"]
    eff = []
    for route, g in S.groupby("route"):
        c = g[g.library.str.contains("Ctrl")].iloc[0]; m = g[g.library.str.contains("Mut")].iloc[0]
        r = {"route": route}
        for k in keys:
            r[k] = np.log2(m[k] / c[k])
        r["me3_only_minus_quiet"] = r["me3_only"] - r["quiet"]
        eff.append(r)
    E = pd.DataFrame(eff).set_index("route").T
    E["realigned_minus_lab"] = E.iloc[:, 1] - E.iloc[:, 0] if E.columns[1].startswith("real") else E.iloc[:, 0] - E.iloc[:, 1]
    E.to_csv(OUT / "route_parity_effects.tsv", sep="\t", float_format="%.5f")
    print(E.round(4).to_string())
    # Per-library share differences between routes (log2 realigned/lab)
    piv = S.set_index(["library", "route"])[keys]
    d = np.log2(piv.xs("realigned_fastp_bt2.5.4", level="route") / piv.xs("lab_trimmomatic_bt2.4.2", level="route"))
    print("\nlog2 share realigned / lab, per library\n", d.round(4).to_string())


if __name__ == "__main__":
    main()
