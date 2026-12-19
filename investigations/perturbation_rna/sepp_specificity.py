#!/usr/bin/env python
# research/investigations/perturbation_rna/sepp_specificity.py
"""Estimate normal granule-versus-other nuclear-RNA specificity per donor."""
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from sepp_reference import SOURCE, OUT, category, POSTNATAL, STATES


def main():
    with h5py.File(SOURCE, "r") as h:
        obs = pd.DataFrame({key:category(h["obs"],key).astype(str)
                           for key in ("author_stage","batch","individual_id",
                                       "dev_state","author_cell_type")})
        matrix = sparse.csr_matrix((h["X/data"][:].astype(np.int32),h["X/indices"][:],
                                    h["X/indptr"][:]),shape=tuple(h["X"].attrs["shape"]))
        ids=h["var/_index"][:].astype(str)
    results=[]
    qc=[]
    for (stage,donor),group in obs[obs.author_stage.isin(POSTNATAL)].groupby(
            ["author_stage","individual_id"]):
        # Ambiguous granule/UBC lineage labels are not used for this specificity score.
        other = group.loc[~group.author_cell_type.isin(["GC","GC/UBC"])]
        for state in ("all_GC","GC_defined","GC_diff_2"):
            gc=group.loc[group.author_cell_type.eq("GC") &
                         group.dev_state.isin(STATES if state=="all_GC" else [state])]
            if min(len(gc),len(other))<25:
                continue
            a=np.asarray(matrix[gc.index].sum(axis=0)).ravel()
            b=np.asarray(matrix[other.index].sum(axis=0)).ravel()
            acpm=1e6*a/a.sum()
            bcpm=1e6*b/b.sum()
            values=np.log2(acpm+1)-np.log2(bcpm+1)
            results.append(pd.DataFrame(dict(stage=stage,donor=donor,state=state,gid=ids,
                                             gc_cpm=acpm,other_cpm=bcpm,specificity=values)))
            qc.append(dict(stage=stage,donor=donor,state=state,gc_nuclei=len(gc),
                           other_nuclei=len(other),gc_total_counts=int(a.sum()),
                           other_total_counts=int(b.sum())))
    all_donors=pd.concat(results,ignore_index=True)
    all_donors.to_csv(OUT/"sepp_specificity_donors.tsv.gz",sep="\t",index=False)
    summary=all_donors.groupby(["stage","state","gid"]).agg(
        n_donors=("donor","nunique"),
        mean_gc_cpm=("gc_cpm","mean"),mean_other_cpm=("other_cpm","mean"),
        specificity=("specificity","mean"),min_specificity=("specificity","min"),
        max_specificity=("specificity","max")).reset_index()
    summary.to_csv(OUT/"sepp_specificity.tsv.gz",sep="\t",index=False)
    pd.DataFrame(qc).to_csv(OUT/"sepp_specificity_samples.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
