#!/usr/bin/env python
# research/investigations/perturbation_rna/zic_adjustment.py
"""Test whether selected Zic KD signatures persist after independent cell-state matching."""
from pathlib import Path
import numpy as np
import pandas as pd
from specificity_adjustment import join_inputs, fit_models, matching_score, FEATURES, AUTOSOMES
from sample_scores import library_inputs, evaluate
from normal_scores import adult_salmon_libraries

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"


def main():
    effects, membership, fields=join_inputs("_verified")
    zic=pd.read_table(OUT/"minto_zic_selected_genes.tsv")
    for (panel,direction),g in zic.groupby(["panel","direction"]):
        membership[(panel,direction)]=set(g.gid)
    gene_rows=[];sample_rows=[]
    for stage,frame in effects.groupby("stage"):
        frame=frame.loc[frame.chrom.isin(AUTOSOMES)&frame.bap1.notna()&
                        frame.biotype.eq("protein_coding")&frame.baseline.ge(10)].dropna(subset=[*FEATURES,*fields]).copy()
        all_ids=set(frame.gid)
        comparisons={}
        for z in ("Zic1","Zic2"):
            down=membership[(z,"loss")]
            up=membership[(z,"gain")]
            comparisons[z+"_loss_vs_other"]=(down&all_ids,all_ids-down-up)
            comparisons[z+"_gain_vs_other"]=(up&all_ids,all_ids-down-up)
            for other in ("etv1","brd4"):
                p=membership[(other,"loss")]
                comparisons[z+"_only_minus_"+other+"_only_loss"]=(down-p,p-down)
            comparisons[z+"_gain_minus_loss"]=(up,down)
        for label,(a,b) in comparisons.items():
            gene_rows.extend(fit_models(frame,stage,label,a,b))
        counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
        eligible=frame.set_index("gid")
        eligible=eligible.loc[eligible.index.intersection(counts.index)].copy()
        logcounts=np.log2(counts.loc[eligible.index]+1)
        for label,(a,b) in comparisons.items():
            if label.endswith("_vs_other"):
                continue
            for method in ("unmatched","length_expression","plus_normal_specificity"):
                item=matching_score(eligible,logcounts,a,b,stage,method)
                if item is None:
                    continue
                score,n_a,n_b,used_a,used_b,total_weight=item
                sample_rows.append(dict(stage=stage,contrast=label,matching=method,
                                       initial_a=n_a,initial_b=n_b,used_a=used_a,used_b=used_b,
                                       total_common_stratum_weight=total_weight,**evaluate(score,meta)))
    pd.DataFrame(gene_rows).to_csv(OUT/"minto_zic_specificity_gene_models.tsv",sep="\t",index=False)
    pd.DataFrame(sample_rows).to_csv(OUT/"minto_zic_specificity_library_models.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
