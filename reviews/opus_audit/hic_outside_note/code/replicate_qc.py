# research/reviews/opus_audit/hic_outside_note/code/replicate_qc.py
"""Per-replicate library composition from the lab's per-animal 100 kb coolers (read-only, h5py):
total contacts, autosomal cis and trans counts, trans fraction, fraction of cis contacts at >= 1 Mb and >= 10 Mb,
and the same for the genotype-merged 100 kb coolers used by Fig 4/7. Partial substitute for the missing
nf-core/hic MultiQC (valid pairs, cis/trans ratio). Usage: python replicate_qc.py <out_tsv>"""
import glob, sys
import h5py, numpy as np, pandas as pd
AUTOS = [f"chr{i}" for i in range(1, 20)]
REP = "/data2/rs_256/hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb"
MER = "/data2/rs_256/hic/cool/cooltools/mark_saddle"
files = [(tp, f.split("/")[-1].split(".")[0], f) for tp in ("P13", "adult") for f in sorted(glob.glob(f"{REP}/{tp}/*.cool"))]
files += [(tp, f"{g}_merged", f"{MER}/{tp}/data/coolers/{g}_100kb.cool") for tp in ("P13", "adult") for g in ("ctrl", "mut")]
rows = []
for tp, name, f in files:
    with h5py.File(f, "r") as h:
        names = [x.decode() if isinstance(x, bytes) else x for x in h["chroms/name"][:]]
        ch = np.array(names)[h["bins/chrom"][:]]
        ci = np.full(len(ch), -1); [ci.__setitem__(ch == c, k) for k, c in enumerate(AUTOS)]
        n = h["pixels/bin1_id"].shape[0]; tot = cis = trans = cis1 = cis10 = diag = 0.0
        for lo in range(0, n, 20_000_000):
            b1 = h["pixels/bin1_id"][lo:lo + 20_000_000]; b2 = h["pixels/bin2_id"][lo:lo + 20_000_000]
            c = h["pixels/count"][lo:lo + 20_000_000].astype(float)
            tot += c.sum(); a1, a2 = ci[b1], ci[b2]; au = (a1 >= 0) & (a2 >= 0)
            t = au & (a1 != a2); s = au & (a1 == a2); d = (b2 - b1)
            trans += c[t].sum(); cis += c[s].sum(); cis1 += c[s & (d >= 10)].sum(); cis10 += c[s & (d >= 100)].sum(); diag += c[s & (d == 0)].sum()
    rows.append(dict(timepoint=tp, library=name, total_contacts=tot, autosomal_cis=cis, autosomal_trans=trans,
                     trans_fraction=trans / (cis + trans), cis_ge_1Mb_fraction_of_cis=cis1 / cis,
                     cis_ge_10Mb_fraction_of_cis=cis10 / cis, same_bin_fraction_of_cis=diag / cis))
    print(rows[-1], flush=True)
d = pd.DataFrame(rows); d.to_csv(sys.argv[1], sep="\t", index=False); print(d.round(4).to_string(index=False))
