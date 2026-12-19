# research/reviews/opus_audit/snp_blocks/code/b6n_check.py
"""C57BL/6N versus C57BL/6J background from sites private to C57BL/6NJ in the Mouse Genomes Project panel.

Sites: ALT only in C57BL/6NJ among the 13 strains (so not B6J reference errors shared with C57BL/10J),
not N in the lab's masked reference. Per library, capped (<= CAP reads per site) alt fraction pooled
genome-wide, per chromosome and per 10 Mb bin, plus the Bap1 neighbourhood (chr14:21-41 Mb, Bap1 at
31.25 Mb). The four wild-type developmental H2AK119ub libraries (DevWT) are the comparison background.
Usage: python b6n_check.py <sites.npz> <libraries.tsv> <counts_dir> <out_dir>
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

CAP = 10.0
BIN = 10_000_000


def main(sites, libs, cdir, odir):
    S = np.load(sites)
    strains = list(S["strains"])
    b6n = np.uint16(1 << strains.index("C57BL_6NJ"))
    priv = (S["mask"] == b6n) & ~S["labN"]
    chroms = list(S["chrom"])
    L = pd.read_csv(libs, sep="\t")
    rows, brow = [], []
    for r in L.itertuples():
        f = Path(cdir) / f"{r.lib}.npz"
        if not f.exists():
            continue
        C = np.load(f)
        idx = C["idx"]
        ok = priv[idx]
        idx = idx[ok]
        a = C["alt"][ok].astype(float)
        n = a + C["ref"][ok]
        m = n > 0
        idx, a, n = idx[m], a[m], n[m]
        sc = np.minimum(1, CAP / n)
        a, n = a * sc, n * sc
        ch = np.array(chroms)[S["ci"][idx]]
        pos = S["pos0"][idx]
        d = pd.DataFrame({"chrom": ch, "bin": pos // BIN, "pos": pos, "a": a, "n": n, "site_alt": (a / n) > 0.5})
        aut = ~d.chrom.isin(["chrX"])
        bap = (d.chrom == "chr14") & (d.pos >= 21_000_000) & (d.pos < 41_000_000)
        rows.append(dict(lib=r.lib, assay=r.assay, genotype=r.genotype, sites_with_reads=int(aut.sum()),
                         reads=float(d.n[aut].sum()), alt_frac=float(d.a[aut].sum() / max(d.n[aut].sum(), 1e-9)),
                         sites_majority_alt=int(d.site_alt[aut].sum()),
                         bap1_sites=int(bap.sum()), bap1_reads=float(d.n[bap].sum()),
                         bap1_alt_frac=float(d.a[bap].sum() / max(d.n[bap].sum(), 1e-9))))
        g = d.groupby(["chrom", "bin"])[["a", "n"]].sum().reset_index()
        g["lib"] = r.lib
        brow.append(g)
    R = pd.DataFrame(rows)
    R.to_csv(Path(odir) / "b6n_private_sites_by_library.tsv", sep="\t", index=False, float_format="%.4g")
    B = pd.concat(brow)
    B.to_csv(Path(odir) / "b6n_private_sites_by_10mb.tsv.gz", sep="\t", index=False, float_format="%.4g")
    print(R.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
