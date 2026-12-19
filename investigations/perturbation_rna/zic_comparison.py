#!/usr/bin/env python
# research/investigations/perturbation_rna/zic_comparison.py
"""Secondary comparator: selected Frank/Minto cultured granule Zic KD genes."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from normal_links import input_effects, FEATURES, AUTOSOMES
from selected import direction_metrics, correlation_rows
from sample_scores import library_inputs, evaluate
from normal_scores import adult_salmon_libraries, balanced_scores

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNA=HERE.parent/"rna/tables"
SOURCE=Path(os.environ["WORK"])/"downloads/literature/12915_2024_1989_MOESM5_ESM.xlsx"


def main():
    data=pd.read_excel(SOURCE,sheet_name="in-vitro Zic-Gene Results")
    data.columns=data.columns.str.strip()
    data=data.rename(columns={"Gene Symbol":"symbol"})
    assert data.symbol.is_unique
    ann=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    unique=ann.loc[~ann.gene_symbol.duplicated(keep=False)].rename(
        columns={"gene_symbol":"symbol","gene_id_unversioned":"gid"})
    data=data.merge(unique[["symbol","gid"]],on="symbol",how="left",validate="one_to_one")
    data.to_csv(OUT/"minto_zic_gene_mapping.tsv.gz",sep="\t",index=False)
    panels=[]
    for zic in ("Zic1","Zic2"):
        effect=data[f"{zic} KDvCtrl Gene Log2FC"]
        fdr=data[f"{zic} KDvCtrl Gene Adjusted p-value"]
        directions=data[f"{zic} KDvCtrl Gene Sig Label"]
        assert ((effect[fdr.lt(.05)]>0)==directions[fdr.lt(.05)].eq("Enriched in KD")).all()
        selected=data.loc[fdr.lt(.05)&data.gid.notna(),["gid","symbol"]].copy()
        selected["panel"]=zic
        selected["published_effect"]=effect.loc[selected.index]
        selected["direction"]=np.where(selected.published_effect>0,"gain","loss")
        selected["fdr"]=fdr.loc[selected.index]
        print(zic,"reported q<0.05",fdr.lt(.05).sum(),"mapped",len(selected),flush=True)
        panels.append(selected)
    panels=pd.concat(panels,ignore_index=True)
    panels.to_csv(OUT/"minto_zic_selected_genes.tsv",sep="\t",index=False)
    effects,normal=input_effects()
    results=[]
    correlations=[]
    samples=[]
    for stage,b in effects.groupby("stage"):
        b=b.loc[b.chrom.isin(AUTOSOMES)&b.bap1.notna()]
        for panel,g in panels.groupby("panel"):
            merged=b.merge(g[["gid","direction","published_effect"]],on="gid",how="left",validate="one_to_one")
            for threshold in (10,50):
                frame=merged.loc[merged.baseline.ge(threshold)]
                correlations.extend(correlation_rows(frame.loc[frame.direction.notna()],stage,panel,threshold))
                for direction in ("loss","gain"):
                    results.extend(direction_metrics(frame,stage,panel,direction,threshold,False))
            counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
            eligible=b.loc[b.baseline.ge(10)].set_index("gid")
            eligible=eligible.loc[eligible.index.intersection(counts.index)]
            logcounts=np.log2(counts.loc[eligible.index]+1)
            for matching in ("unmatched","length_baseline"):
                up=eligible.index.intersection(g.loc[g.direction.eq("gain"),"gid"])
                down=eligible.index.intersection(g.loc[g.direction.eq("loss"),"gid"])
                score,used_up,used_down,w1,w2=balanced_scores(eligible,up,down,logcounts,matching)
                samples.append(dict(stage=stage,panel=panel,matching=matching,initial_up=len(up),initial_down=len(down),
                                    used_up=used_up,used_down=used_down,**evaluate(score,meta)))
    pd.DataFrame(results).to_csv(OUT/"minto_zic_selected_direction_metrics.tsv",sep="\t",index=False)
    pd.DataFrame(correlations).to_csv(OUT/"minto_zic_selected_correlations.tsv",sep="\t",index=False)
    pd.DataFrame(samples).to_csv(OUT/"minto_zic_library_models.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
