#!/usr/bin/env python
# research/investigations/perturbation_rna/nominal_pair_qc.py
"""Check expression similarity across nominal replicate numbers without assuming paired animals."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from assemble_counts import residual_correlations

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
RNA = HERE.parent / "rna/tables"


def main():
    membership=pd.read_table(OUT/"public_contrast_membership.tsv")
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv").set_index("gene_id")
    results=[]
    pairs=[]
    for measure in ("exon","body","introns"):
        path=OUT/("star_counts_primary.tsv.gz" if measure=="exon" else "body_counts_"+measure+".tsv.gz")
        counts=pd.read_table(path,index_col="gene_id")
        expression=np.log2(1e6*counts/counts.sum(axis=0)+.25)
        genes=annotation.loc[annotation.biotype.eq("protein_coding")&annotation.chrom.isin([f"chr{i}" for i in range(1,20)])]
        ids=expression.index.intersection(genes.index)
        for panel in ("etv1_provisional","etv1","top1_2b"):
            group=membership.loc[membership.contrast.eq(panel)]
            if group.empty:
                continue
            controls=group.loc[group.condition.eq("control")].sort_values("rep")
            treated=group.loc[group.condition.eq("perturbed")].sort_values("rep")
            if len(controls)!=6 or len(treated)!=6:
                raise RuntimeError(f"Expected six nominal groups for {panel}")
            if panel.startswith("etv1"):
                if controls.rep.tolist()!=list(range(1,7)) or treated.rep.tolist()!=list(range(1,7)):
                    continue
            else:
                # A different control-set fingerprint does not justify assigning arbitrary replicate numbers.
                if controls.rep.tolist()!=list(range(7,13)) or treated.rep.tolist()!=list(range(1,7)):
                    continue
            left=expression.loc[ids,controls.run_accession]
            right=expression.loc[ids,treated.run_accession]
            measurable=left.mean(axis=1).ge(1)&right.mean(axis=1).ge(1)
            x=left.loc[measurable].to_numpy(); y=right.loc[measurable].to_numpy()
            matrix=residual_correlations(x,y)
            assert np.isfinite(matrix).all()
            actual=np.diag(matrix).mean()
            null=np.array([matrix[np.arange(6),permutation].mean() for permutation in itertools.permutations(range(6))])
            results.append(dict(panel=panel,measure=measure,n_genes=len(x),observed_mean=actual,
                                null_mean=null.mean(),null_low=np.quantile(null,.025),null_high=np.quantile(null,.975),
                                exact_label_permutation_p=float(np.mean(null>=actual)),
                                best_mean=float(null.max())))
            for i,a in enumerate(controls.itertuples(index=False)):
                for j,b in enumerate(treated.itertuples(index=False)):
                    pairs.append(dict(panel=panel,measure=measure,control=a.run_accession,control_rep=a.rep,
                                      perturbed=b.run_accession,perturbed_rep=b.rep,nominal_pair=(i==j),
                                      residual_correlation=matrix[i,j]))
    pd.DataFrame(results).to_csv(OUT/"nominal_pair_qc.tsv",sep="\t",index=False)
    pd.DataFrame(pairs).to_csv(OUT/"nominal_pair_matrix.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
