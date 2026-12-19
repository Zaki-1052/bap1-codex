#!/usr/bin/env python
# research/investigations/perturbation_rna/published_normal.py
"""Recover Zhao's selected sync-TRAP normal developmental modules and guide table."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from selected import bap1_inputs, direction_metrics, correlation_rows, AUTOSOMES

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
WORK=Path(os.environ["WORK"])
SOURCE=WORK/"downloads/nuclear/41556_2026_2043_MOESM3_ESM.xlsx"
RNA=HERE.parent/"rna/tables"


def main():
    book=pd.ExcelFile(SOURCE)
    raw=pd.read_excel(book,sheet_name="Supplementary Table 2",header=None)
    tx=pd.read_table(RNA/"gencode_vM10_transcript_gene.tsv")
    tx["tx"]=tx.transcript_id.str.split(".").str[0]
    tx["gid"]=tx.gene_id.str.split(".").str[0]
    assert tx.tx.is_unique
    columns=["tx","name"]+[f"input_d4_{i}" for i in range(1,5)]+[f"IP_d4_{i}" for i in range(1,4)]+[
        f"GFP_d4_{i}" for i in range(1,7)]+[f"input_d8_{i}" for i in range(1,5)]+[
        f"IP_d8_{i}" for i in range(1,4)]+[f"GFP_d8_{i}" for i in range(1,8)]
    assert len(columns)==29
    frames=[]
    for panel,offset,direction in [("d4_enriched",0,"loss"),("d8_enriched",30,"gain")]:
        block=raw.iloc[3:,offset:offset+29].copy()
        block.columns=columns
        block=block.loc[block.tx.notna()].copy()
        assert block.tx.str.startswith("ENSMUST").all()
        block["panel"]=panel
        block["direction"]=direction
        block["d4_mean_GFP"]=block.filter(regex="^GFP_d4").mean(axis=1)
        block["d8_mean_GFP"]=block.filter(regex="^GFP_d8").mean(axis=1)
        block["normal_d8_minus_d4"]=block.d8_mean_GFP-block.d4_mean_GFP
        for stage in ("d4","d8"):
            block[f"{stage}_gfp_minus_input"]=block[f"{stage}_mean_GFP"]-block.filter(regex=f"^input_{stage}").mean(axis=1)
            block[f"{stage}_gfp_minus_noIVE_IP"]=block[f"{stage}_mean_GFP"]-block.filter(regex=f"^IP_{stage}").mean(axis=1)
        frames.append(block)
    normal=pd.concat(frames,ignore_index=True)
    assert normal.tx.is_unique
    normal=normal.merge(tx[["tx","gid","gene_symbol"]],on="tx",how="left",validate="one_to_one")
    normal.to_csv(OUT/"zhao_published_normal_transcripts.tsv.gz",sep="\t",index=False)
    genes=[]
    for (panel,gid),group in normal.dropna(subset=["gid"]).groupby(["panel","gid"]):
        direction=group.direction.iloc[0]
        genes.append(dict(panel=panel,gid=gid,direction=direction,
                          n_transcripts=len(group),published_effect=group.normal_d8_minus_d4.median(),
                          gfp_minus_input=(group.d4_gfp_minus_input if direction=="loss" else group.d8_gfp_minus_input).median(),
                          gfp_minus_noIVE_IP=(group.d4_gfp_minus_noIVE_IP if direction=="loss" else group.d8_gfp_minus_noIVE_IP).median()))
    genes=pd.DataFrame(genes)
    genes.to_csv(OUT/"zhao_published_normal_genes.tsv",sep="\t",index=False)
    print(normal.groupby("panel").agg(n_transcripts=("tx","size"),n_mapped=("gid","count"),
        n_genes=("gid","nunique"),min_effect=("normal_d8_minus_d4","min"),
        max_effect=("normal_d8_minus_d4","max")).to_string())
    print(genes.groupby("panel").agg(n_genes=("gid","size"),min_gfp_minus_input=("gfp_minus_input","min"),
              min_gfp_minus_noIVE_IP=("gfp_minus_noIVE_IP","min")).to_string())
    # Cross-perturbation developmental prediction. Here positive normal change
    # corresponds to day 8 maturation, so a negative Bap1 relationship indicates
    # relative attenuation of that normal developmental transition.
    models=[]
    correlations=[]
    effects=bap1_inputs()
    for stage,frame in effects.groupby("stage"):
        eligible=frame.loc[frame.chrom.isin(AUTOSOMES) & frame.bap1.notna()]
        for threshold in (10,50):
            data=eligible.loc[eligible.baseline.ge(threshold)]
            for panel,sub in genes.groupby("panel"):
                joined=data.merge(sub,on="gid",how="left",validate="one_to_one")
                direction=sub.direction.iloc[0]
                for long_genes in (False,True):
                    models.extend(direction_metrics(joined,stage,panel,direction,threshold,long_genes))
            both=data.merge(genes,on="gid",how="inner",validate="one_to_many")
            if both.gid.duplicated().any():
                print("genes in both normal modules",both.loc[both.gid.duplicated(keep=False),"gid"].unique())
                both=both.loc[~both.gid.duplicated(keep=False)]
            correlations.extend(correlation_rows(both,stage,"zhao_selected_normal",threshold))
    pd.DataFrame(models).to_csv(OUT/"zhao_published_normal_bap1_metrics.tsv",sep="\t",index=False)
    pd.DataFrame(correlations).to_csv(OUT/"zhao_published_normal_bap1_correlations.tsv",sep="\t",index=False)
    guides=pd.read_excel(book,sheet_name="Supplementary Table 5",header=2)
    guides.to_csv(OUT/"zhao_guide_table.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
