# research/reviews/opus_audit/parmar_method/code/tally_matrix.py
"""Sum computeMatrix scale-regions bins per sample ("length-scaled abundance").

Reads the chunked computeMatrix .gz outputs written by run_computematrix.sh
(header line '@{json}', then per region: chrom start end name score strand
followed by n_samples x n_bins values), checks the header (body 20000, bin 10,
no flanks, missing-as-zero, skip-zeros, sample order) and writes one TSV row
per region with the per-sample sum over that sample's 2000 bins.

It also writes the lab tally exactly as /data2/rs_256/hic/cool/mariner_hi-c/
lab/pipeline-scripts/media_ap_tests/tally_signal_ctrlmut.py computes it
(pandas read of the .tab with header=2, chunks of 2001 columns overlapping by
one, which adds the first bin of the next sample to each sample except the
last). The lab reads the --outFileNameMatrix .tab; the values are the same as
in the .gz matrix body, so we reproduce its column arithmetic on the .gz values.

Usage: python tally_matrix.py <chunk_dir> <out_prefix>
"""
import glob
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd

EXPECTED_SAMPLES = [f"H2AK119ub{g}{i}" for g in ("Ctrl", "Mut") for i in range(1, 7)]


def read_chunk(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline()
        if not header.startswith("@"):
            raise ValueError(f"{path}: missing @ header")
        meta = json.loads(header[1:])
        checks = {
            "body": all(b == 20000 for b in meta["body"]),
            "upstream": all(u == 0 for u in meta["upstream"]),
            "downstream": all(d == 0 for d in meta["downstream"]),
            "bin size": all(b == 10 for b in meta["bin size"]),
            "missing data as zero": meta["missing data as zero"] is True,
            "skip zeros": meta["skip zeros"] is True,
            "samples": meta["sample_labels"] == EXPECTED_SAMPLES,
        }
        if not all(checks.values()):
            raise ValueError(f"{path}: header check failed {checks} {meta}")
        bounds = meta["sample_boundaries"]
        nbin = bounds[1] - bounds[0]
        if nbin != 2000 or len(bounds) != 13:
            raise ValueError(f"{path}: unexpected boundaries {bounds}")
        rows, sums, labsums = [], [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            vals = np.array(f[6:], dtype=float)
            if vals.size != 12 * nbin:
                raise ValueError(f"{path}: row with {vals.size} values")
            if np.isnan(vals).any():
                raise ValueError(f"{path}: NaN despite missing-as-zero")
            m = vals.reshape(12, nbin)
            sums.append(m.sum(axis=1))
            # lab tally: sample k sums columns [k*2000, k*2000+2001) of the flat row
            lab = [vals[k * nbin: min(k * nbin + nbin + 1, vals.size)].sum() for k in range(12)]
            labsums.append(lab)
            rows.append(f[:6])
    return meta, rows, np.array(sums), np.array(labsums)


def main():
    chunk_dir, out_prefix = sys.argv[1], sys.argv[2]
    paths = sorted(glob.glob(os.path.join(chunk_dir, "chunk_?.mat.gz")))
    if len(paths) != 4:
        raise SystemExit(f"expected 4 chunk matrices in {chunk_dir}, found {paths}")
    frames, lab_frames = [], []
    n_in = 0
    for p in paths:
        meta, rows, sums, labsums = read_chunk(p)
        n_in += sum(1 for _ in open(p.replace(".mat.gz", ""))) if os.path.exists(p.replace(".mat.gz", "")) else 0
        r = pd.DataFrame(rows, columns=["chrom", "start", "end", "name", "score", "strand"])
        frames.append(pd.concat([r, pd.DataFrame(sums, columns=EXPECTED_SAMPLES)], axis=1))
        lab_frames.append(pd.concat([r, pd.DataFrame(labsums, columns=EXPECTED_SAMPLES)], axis=1))
        print(f"{p}: {len(rows)} regions kept")
    out = pd.concat(frames, ignore_index=True)
    lab = pd.concat(lab_frames, ignore_index=True)
    out.to_csv(out_prefix + "_sums.tsv.gz", sep="\t", index=False)
    lab.to_csv(out_prefix + "_labtally.tsv.gz", sep="\t", index=False)
    rel = (lab[EXPECTED_SAMPLES].values - out[EXPECTED_SAMPLES].values) / np.maximum(out[EXPECTED_SAMPLES].values, 1e-12)
    print(f"regions in BED chunks: {n_in}; regions kept (skipZeros): {len(out)}")
    print(f"lab-tally vs exact sum, relative difference: median {np.median(rel):.2e}, max {np.max(np.abs(rel)):.2e}")


if __name__ == "__main__":
    main()
