#!/usr/bin/env python
# research/investigations/perturbation_rna/coverage_contrasts.py
"""Compare released FANS aggregate exon/body coverage and long-gene gradients."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
from normal_links import input_effects

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
COVERAGE=OUT/"coverage"
FANS="GSE339044_RNAseq_FANS_IVEd8_"
TRACKS={
    "ctrl_1":FANS+"ctrl_1",
    "ctrl_2":FANS+"ctrl_2",
    "ctrl_3":FANS+"ctrl_3",
    "etv1":FANS+"etv1-sg1-2",
    "top1_2b":FANS+"top1_2b-sg1-2",
    "slc8a1":FANS+"slc8a1-eKD"
}
FEATURES=["exon_union","intron_only","full_body","body5p","body3p",
          "body5p_intronic","body3p_intronic"]


def load_tracks():
    matrices={}
    for label,name in TRACKS.items():
        marker=COVERAGE/f"{name}.json"
        if not marker.is_file():
            continue
        values=pd.read_table(COVERAGE/f"{name}.tsv.gz")
        assert not values.duplicated(["gene_id","feature"]).any()
        # Every feature is the same genomic length across all tracks.
        matrices[label]=values.pivot(index="gene_id",columns="feature",values="mean_signal")
    return matrices


def pairing(ctrl,kd,annotation):
    a=ctrl.rename(columns=lambda name:"ctrl_"+name)
    b=kd.rename(columns=lambda name:"kd_"+name)
    frame=annotation.merge(a,left_on="gene_id",right_index=True,validate="one_to_one")
    frame=frame.merge(b,left_on="gene_id",right_index=True,validate="one_to_one")
    for feature in FEATURES:
        x=frame["ctrl_"+feature]
        y=frame["kd_"+feature]
        with np.errstate(divide="ignore",invalid="ignore"):
            frame[f"lfc_{feature}_pc1"]=np.log2((y+1)/(x+1))
            frame[f"lfc_{feature}_pc0"]=np.log2(y/x).where((x>0)&(y>0))
    high=frame.biotype.eq("protein_coding") & ~frame.overlap_other_gene & (
         frame.ctrl_exon_union>=1)&(frame.kd_exon_union>=1)
    offset=frame.loc[high,"lfc_exon_union_pc0"].median()
    for feature in FEATURES:
        for pc in ("pc1","pc0"):
            frame[f"lfc_{feature}_{pc}_median_centered"]=frame[f"lfc_{feature}_{pc}"]-offset
    for pc in ("pc1","pc0"):
        frame[f"intronic_gradient_{pc}"]=frame[f"lfc_body3p_intronic_{pc}"]-frame[f"lfc_body5p_intronic_{pc}"]
        frame[f"body_gradient_{pc}"]=frame[f"lfc_body3p_{pc}"]-frame[f"lfc_body5p_{pc}"]
    frame["exon_median_offset"]=offset
    frame["n_offset_genes"]=int(high.sum())
    return frame


def concordance(frame,panel):
    pub=pd.read_table(OUT/"published_gene_sets_verified.tsv")
    genes=pub.loc[pub.panel.eq(panel),["gid","published_effect","direction"]]
    merged=frame.merge(genes,left_on="gene_id_unversioned",right_on="gid",how="inner",
                       validate="one_to_one")
    records=[]
    for feature in ("exon_union","intron_only","full_body"):
        for min_signal in (0,1):
            for clean in (False,True):
                data=merged.loc[merged["ctrl_"+feature].ge(min_signal)&
                    merged.published_effect.notna() & merged[f"lfc_{feature}_pc1"].notna()]
                if clean:
                    data=data.loc[~data.overlap_other_gene]
                x=data.published_effect
                y=data[f"lfc_{feature}_pc1_median_centered"]
                if len(data)<5:
                    continue
                records.append(dict(feature=feature,min_control_signal=min_signal,exclude_overlaps=clean,
                      n=len(data),pearson=pearsonr(x,y).statistic,spearman=spearmanr(x,y).statistic,
                      sign_agreement=float((np.sign(x)==np.sign(y)).mean()),
                      median_abs_difference=float(np.median(np.abs(x-y))),
                      mean_raw_lfc=data[f"lfc_{feature}_pc1"].mean()))
    return records


def binned_effects(frame):
    data=frame.loc[frame.biotype.eq("protein_coding")&frame.ctrl_exon_union.ge(1)].copy()
    data["length"]=data.end-data.start
    data["length_decile"]=pd.qcut(data.length,10,duplicates="drop",labels=False)
    data["expression_decile"]=pd.qcut(data.ctrl_exon_union,10,duplicates="drop",labels=False)
    rows=[]
    for (length,expression),g in data.groupby(["length_decile","expression_decile"]):
        for clean in (False,True):
            block=g.loc[~g.overlap_other_gene] if clean else g
            if len(block)<3:
                continue
            rows.append(dict(length_decile=length,expression_decile=expression,exclude_overlaps=clean,
                         n=len(block),length_median=block.length.median(),
                         exon_baseline_median=block.ctrl_exon_union.median(),
                         exon_effect_mean=block.lfc_exon_union_pc1_median_centered.mean(),
                         exon_effect_median=block.lfc_exon_union_pc1_median_centered.median(),
                         intronic_effect_mean=block.lfc_intron_only_pc1_median_centered.mean()))
    return rows


def gradient(frame,panel):
    membership=pd.read_table(OUT/"published_gene_sets_verified.tsv")
    lookup=membership.loc[membership.panel.eq(panel),["gid","direction"]]
    data=frame.merge(lookup,left_on="gene_id_unversioned",right_on="gid",how="left",validate="one_to_one")
    data=data.loc[data.biotype.eq("protein_coding")&(data.end-data.start>=100000)]
    data["direction"]=data.direction.fillna("other_not_listed")
    rows=[]
    for threshold in (.1,1,5):
        base=data.loc[data.ctrl_body5p_intronic.ge(threshold)&data.ctrl_body3p_intronic.ge(threshold)]
        for clean in (False,True):
            frame=base.loc[~base.overlap_other_gene] if clean else base
            for label,g in [("all",frame)]+list(frame.groupby("direction")):
                for pc in ("pc0","pc1"):
                    valid=g[f"intronic_gradient_{pc}"].notna()
                    h=g.loc[valid]
                    if len(h)<3:
                        continue
                    v=h[f"intronic_gradient_{pc}"]
                    rows.append(dict(threshold=threshold,exclude_overlaps=clean,group=label,pc=pc,
                                     n=len(v),mean_gradient=float(v.mean()),median_gradient=float(v.median()),
                                     n_negative=int(v.lt(0).sum()),n_positive=int(v.gt(0).sum()),
                                     n_below_neg025=int(v.le(-.25).sum()),n_above_pos025=int(v.ge(.25).sum()),
                                     mean_5p=h[f"lfc_body5p_intronic_{pc}_median_centered"].mean(),
                                     mean_3p=h[f"lfc_body3p_intronic_{pc}_median_centered"].mean()))
    return rows


def bap1_correlations(frame,panel,effects):
    rows=[]
    ann=frame[["gene_id_unversioned","overlap_other_gene","ctrl_exon_union","ctrl_intron_only",
               "lfc_exon_union_pc1_median_centered","lfc_intron_only_pc1_median_centered",
               "lfc_full_body_pc1_median_centered"]]
    for stage,b in effects.groupby("stage"):
        merged=b.merge(ann,left_on="gid",right_on="gene_id_unversioned",validate="one_to_one")
        for feature in ("exon_union","intron_only","full_body"):
            effect=f"lfc_{feature}_pc1_median_centered"
            for threshold in (1,5):
                for clean in (False,True):
                    g=merged.loc[merged.baseline.ge(10)&merged.bap1.notna()&
                                  merged.biotype.eq("protein_coding")&merged[effect].notna()&
                                  merged.ctrl_exon_union.ge(threshold)]
                    if clean:
                        g=g.loc[~g.overlap_other_gene]
                    if len(g)<5:
                        continue
                    rows.append(dict(stage=stage,feature=feature,threshold=threshold,
                                     exclude_overlaps=clean,n=len(g),
                                     pearson=pearsonr(g[effect],g.bap1).statistic,
                                     spearman=spearmanr(g[effect],g.bap1).statistic))
    return rows


def main():
    tracks=load_tracks()
    annotation=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz")
    assert annotation.gene_id.is_unique
    effects,_=input_effects()
    concordances=[];gradients=[];bins=[];associations=[]
    for ctrl in ("ctrl_1","ctrl_2","ctrl_3"):
        for kd in ("etv1","top1_2b","slc8a1"):
            if not {ctrl,kd}.issubset(tracks):
                continue
            label=f"{kd}_vs_{ctrl}"
            frame=pairing(tracks[ctrl],tracks[kd],annotation)
            frame.to_csv(OUT/f"coverage_{label}.tsv.gz",sep="\t",index=False)
            if kd!="slc8a1":
                concordances.extend(dict(pair=label,**r) for r in concordance(frame,kd))
            gradients.extend(dict(pair=label,**r) for r in gradient(frame,kd))
            bins.extend(dict(pair=label,**r) for r in binned_effects(frame))
            associations.extend(dict(pair=label,**r) for r in bap1_correlations(frame,kd,effects))
    if concordances:
        pd.DataFrame(concordances).to_csv(OUT/"coverage_published_concordance.tsv",sep="\t",index=False)
    if gradients:
        pd.DataFrame(gradients).to_csv(OUT/"coverage_intronic_gradients.tsv",sep="\t",index=False)
        pd.DataFrame(bins).to_csv(OUT/"coverage_length_expression_bins.tsv",sep="\t",index=False)
        pd.DataFrame(associations).to_csv(OUT/"coverage_bap1_correlations.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
