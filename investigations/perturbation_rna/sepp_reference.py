#!/usr/bin/env python
# research/investigations/perturbation_rna/sepp_reference.py
"""Pseudobulk independent normal cerebellar granule-state RNA measurements.

Source is the CELLxGENE mouse H5AD from Sepp et al. 2023,
DOI 10.1038/s41586-023-06884-x. Use original age/state annotations.
"""
from pathlib import Path
import os
import hashlib
import json
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
SOURCE = Path(os.environ["WORK"]) / "downloads/perturbation_rna/sepp_mouse.h5ad"
CHECKSUM = "5b0ce6dec97e3c45deb36205000df564ce0c13c22fe35529309ea2723b76199b"
POSTNATAL = ["P0", "P4", "P7", "P14", "adult (9 weeks)"]
STATES = ["GCP", "GC_diff_1", "GC_diff_2", "GC_defined"]


def category(group, key):
    item = group[key]
    return pd.Categorical.from_codes(item["codes"][:], item["categories"][:].astype(str))


def main():
    with SOURCE.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == CHECKSUM
    with h5py.File(SOURCE, "r") as h:
        obs = pd.DataFrame({key: category(h["obs"], key).astype(str)
                           for key in ("author_stage", "batch", "individual_id", "donor_id",
                                       "precisest_label", "dev_state", "author_cell_type",
                                       "assay", "sex", "tissue_fragment")})
        ids = h["var/_index"][:].astype(str)
        assert len(set(ids)) == len(ids)
        annotations = pd.DataFrame(dict(gid=ids, symbol=category(h["var"], "feature_name"),
                                        feature_type=category(h["var"], "feature_type")))
        counts = h["X"]
        assert counts.attrs["encoding-type"] == "csr_matrix"
        values = counts["data"][:]
        assert np.all(np.isfinite(values)) and np.all(values >= 0)
        assert np.array_equal(values, values.astype(np.int32))
        matrix = sparse.csr_matrix((values.astype(np.int32), counts["indices"][:],
                                    counts["indptr"][:]), shape=tuple(counts.attrs["shape"]))
        assert matrix.shape == (len(obs), len(ids))
        citation = h["uns/citation"][()].decode()
    print("input", SOURCE.name, CHECKSUM, matrix.shape, matrix.nnz, citation, flush=True)
    keep = obs.author_stage.isin(POSTNATAL) & obs.author_cell_type.eq("GC") & obs.dev_state.isin(STATES)
    subset = obs.loc[keep]
    results = []
    meta = []
    for (stage, donor), sample in subset.groupby(["author_stage", "individual_id"]):
        # SN038 and SN039 originate from the same P4 animal and are combined.
        assert sample.donor_id.nunique() == 1 and sample.sex.nunique() == 1 and sample.assay.nunique() == 1
        for state, cells in [("all_GC", sample)] + list(sample.groupby("dev_state")):
            pseudobulk = np.asarray(matrix[cells.index].sum(axis=0)).ravel()
            total = int(pseudobulk.sum())
            label = f"sample_{len(meta)+1:03d}"
            meta.append(dict(sample=label, stage=stage, state=state, donor=donor,
                             sex=sample.sex.iloc[0], assay=sample.assay.iloc[0],
                             batches=";".join(sorted(cells.batch.unique())),
                             n_nuclei=len(cells), total_counts=total))
            results.append(pseudobulk)
    meta = pd.DataFrame(meta)
    print(meta.to_string(index=False))
    table = pd.DataFrame(np.column_stack(results), columns=meta["sample"])
    table.insert(0, "gid", ids)
    table.to_csv(OUT / "sepp_pseudobulk_counts.tsv.gz", sep="\t", index=False)
    meta.to_csv(OUT / "sepp_pseudobulk_samples.tsv", sep="\t", index=False)
    annotations.to_csv(OUT / "sepp_gene_annotation.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    main()
