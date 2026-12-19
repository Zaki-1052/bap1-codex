# research/reviews/opus_audit/norm_compare/code/export_r.py
"""Write the bin matrices as raw little-endian int32 (libraries x bins, C order) for R's readBin.
R reads them as matrix(v, nrow = nbins, ncol = nlib): column j is library j in the order of the sidecar file."""
import sys

import numpy as np
import pandas as pd

from config import SCRATCH, UNIT

MAT = SCRATCH / "matrices"


def main(suffix=""):
    lc = pd.read_csv(UNIT / "results" / f"library_counts{suffix}.tsv", sep="\t")
    for (system, mark), sub in lc.groupby(["system", "mark"], sort=False):
        tag = f"{system}_{mark}{suffix}"
        for res in ["bin1k", "bin10k"]:
            M = np.load(MAT / f"{tag}_{res}.npy")
            if M.shape[0] != len(sub) or M.max() > np.iinfo(np.int32).max:
                raise RuntimeError(f"{tag} {res}: shape {M.shape} or overflow")
            M.astype("<i4").tofile(MAT / f"{tag}_{res}.i32")
            with open(MAT / f"{tag}_{res}.dims", "w") as fh:
                fh.write(f"{M.shape[0]}\t{M.shape[1]}\n" + "\n".join(sub.name) + "\n")
        print(tag, "exported", flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
