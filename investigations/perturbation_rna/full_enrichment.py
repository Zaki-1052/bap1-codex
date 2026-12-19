#!/usr/bin/env python
# research/investigations/perturbation_rna/full_enrichment.py
"""Directional enrichment within complete tested public RNA gene populations."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from normal_links import input_effects,AUTOSOMES
from full_effects import effect_tables

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNG=np.random.default_rng(50263)


def weighted_risk(data,weights):
    selected=data.external_selected.to_numpy()
    outcome=data.same_bap1_significant.to_numpy()
    risk_a=np.sum(weights*selected*outcome)/np.sum(weights*selected)
    risk_b=np.sum(weights*(~selected)*outcome)/np.sum(weights*(~selected))
    return risk_a,risk_b,risk_a/risk_b if risk_b>0 else np.nan


def matched_weight(frame):
    frame=frame.copy()
    frame["length_bin"]=pd.qcut(np.log10(frame.length),5,labels=False)
    frame["bap_baseline_bin"]=pd.qcut(frame.baseline,5,labels=False,duplicates="drop")
    frame["external_baseline_bin"]=pd.qcut(frame.control_CPM,5,labels=False,duplicates="drop")
    counts=frame.groupby(["length_bin","bap_baseline_bin","external_baseline_bin","external_selected"],observed=True).size().unstack(fill_value=0)
    assert {False,True}.issubset(counts.columns)
    supported=counts.loc[(counts[True]>0)&(counts[False]>0)]
    result=frame.merge(supported.rename(columns={True:"n_selected",False:"n_other"}).reset_index(),
        on=["length_bin","bap_baseline_bin","external_baseline_bin"],validate="many_to_one")
    result["analysis_weight"]=np.where(result.external_selected,1,result.n_selected/result.n_other)
    return result


def block_interval(data,weights):
    # Use the fixed predeclared matching weights; genomic blocks are the
    # resampling units. This is conditional genomic uncertainty.
    part=data.copy()
    part["selected_total"]=weights*part.external_selected
    part["other_total"]=weights*~part.external_selected
    part["selected_hits"]=part.selected_total*part.same_bap1_significant
    part["other_hits"]=part.other_total*part.same_bap1_significant
    sums=part.groupby("block")[["selected_total","other_total","selected_hits","other_hits"]].sum().to_numpy()
    sampled=sums[RNG.integers(0,len(sums),size=(1000,len(sums)))].sum(axis=1)
    with np.errstate(divide="ignore",invalid="ignore"):
        a=sampled[:,2]/sampled[:,0]
        b=sampled[:,3]/sampled[:,1]
        risk=a/b
    finite=np.isfinite(risk)
    return tuple(np.quantile(risk[finite],[.025,.975])) if finite.any() else (np.nan,np.nan)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure",choices=["exon","body","introns"],default="exon")
    args=parser.parse_args()
    directory=OUT/("public_de" if args.measure=="exon" else "public_de_"+args.measure)
    tables=effect_tables(directory)
    effects,_=input_effects()
    rows=[]
    for stage,lab in effects.groupby("stage"):
        b=lab.loc[lab.chrom.isin(AUTOSOMES)&lab.biotype.eq("protein_coding")&
                  lab.baseline.ge(10)&lab.bap1.notna()].copy()
        for panel,external in tables.items():
            if panel not in ("etv1","etv1_provisional","top1_2b","brd4"):
                continue
            ext=external[["gid","logFC","FDR","control_CPM"]]
            frame=b.merge(ext,on="gid",validate="one_to_one")
            frame=frame.loc[frame.control_CPM.ge(1)]
            for long_only in (False,True):
                full=frame.loc[frame.length.ge(100000) if long_only else np.ones(len(frame),dtype=bool)]
                for threshold in ("external_fdr01","external_abs0.585"):
                    for direction,sign in (("loss",-1),("gain",1)):
                        if threshold=="external_fdr01":
                            target=full.FDR.lt(.01)&(sign*full.logFC>0)
                            background=full.FDR.ge(.01)
                        else:
                            target=sign*full.logFC>=.585
                            background=full.logFC.abs()<.1
                        data=full.loc[target|background].copy()
                        data["external_selected"]=target.loc[data.index].to_numpy()
                        data["same_bap1_significant"]=(sign*data.bap1>0)&data.q.lt(.05)
                        data["opposite_bap1_significant"]=(sign*data.bap1<0)&data.q.lt(.05)
                        if min(data.external_selected.sum(),(~data.external_selected).sum())<5:
                            continue
                        for model,subset in [("unmatched",data),("matched_baseline_length",matched_weight(data))]:
                            if len(subset)==0:
                                continue
                            weights=np.ones(len(subset)) if model=="unmatched" else subset.analysis_weight.to_numpy()
                            risk_a,risk_b,ratio=weighted_risk(subset,weights)
                            low,high=block_interval(subset,weights)
                            a=subset.loc[subset.external_selected]
                            background_data=subset.loc[~subset.external_selected]
                            rows.append(dict(stage=stage,panel=panel,long_only=long_only,threshold=threshold,
                                direction=direction,comparison=model,n_selected=len(a),n_background=len(background_data),
                                n_selected_same_sig=int(a.same_bap1_significant.sum()),
                                n_background_same_sig=int(background_data.same_bap1_significant.sum()),
                                n_selected_opposite_sig=int(a.opposite_bap1_significant.sum()),
                                n_background_opposite_sig=int(background_data.opposite_bap1_significant.sum()),
                                n_selected_concordant_large=int((sign*a.bap1>=.25).sum()),
                                n_selected_opposite_large=int((sign*a.bap1<=-.25).sum()),
                                n_selected_nearzero=int(a.bap1.abs().lt(.1).sum()),
                                selected_weight_sum=weights[subset.external_selected].sum(),
                                background_weight_sum=weights[~subset.external_selected].sum(),
                                risk_selected=risk_a,risk_background=risk_b,risk_ratio=ratio,
                                ci_low=low,ci_high=high))
    pd.DataFrame(rows).to_csv(OUT/f"full_{args.measure}_directional_enrichment.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
