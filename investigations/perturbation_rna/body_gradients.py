#!/usr/bin/env python
# research/investigations/perturbation_rna/body_gradients.py
"""Matched-reference FANS intronic 5′ to 3′ response within each biological library."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import t,ttest_ind
from statsmodels.stats.multitest import multipletests
from shared_control_difference import difference as shared_difference

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
ENDS={"main":([0,1,2],[7,8,9]),
      "interior":([1,2,3],[6,7,8]),
      "halves":(list(range(5)),list(range(5,10))),
      "outer_fifth":([0,1],[8,9])}
MIN_BP=5000


def compare(a,b):
    """Welch difference a minus b and its biological-library interval."""
    a=np.asarray(a);b=np.asarray(b)
    est=a.mean()-b.mean()
    sa=a.var(ddof=1)/len(a)
    sb=b.var(ddof=1)/len(b)
    se=np.sqrt(sa+sb)
    dof=(sa+sb)**2/(sa**2/(len(a)-1)+sb**2/(len(b)-1))
    half=t.ppf(.975,dof)*se
    return dict(effect=float(est),ci_low=float(est-half),ci_high=float(est+half),
                n_control=len(b),n_perturbed=len(a),welch_df=float(dof))


def aggregate_region(counts,annotation,deciles):
    ids=annotation.index[annotation.decile.isin(deciles)]
    x=counts.loc[ids].groupby(annotation.loc[ids,"gid"]).sum()
    length=annotation.loc[ids].groupby("gid").length.sum()
    return x,length


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant",choices=["sense","noclip"],default="sense")
    args=parser.parse_args()
    variant=args.variant
    field="sense" if variant=="sense" else "no_clip_or_insertion"
    suffix="" if variant=="sense" else "_noclip"
    deciles=pd.read_table(OUT/f"reference_intronic_deciles_{field}.tsv.gz",index_col="GeneID")
    annotation=pd.read_table(OUT/"reference_intronic_decile_annotation.tsv.gz").set_index("GeneID")
    assert set(deciles.index)==set(annotation.index)
    annotation=annotation.loc[deciles.index]
    total=deciles.groupby(annotation.gid).sum()
    meta=pd.read_table(OUT/"public_contrast_membership.tsv")
    gene_ann=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz").set_index("gene_id_unversioned")
    pub=pd.read_table(OUT/"published_gene_sets_verified.tsv")
    parent=pd.read_table(HERE.parent/"long_genes/results/lab100_genes.tsv.gz").set_index("gid")
    gene_results=[]
    library_results=[]
    direct=[]
    primary_ratios={}
    primary_groups={}
    for contrast,g in meta.groupby("contrast"):
        if contrast not in ("etv1","etv1_provisional","top1_2b","slc8a1_all12","fans_top_ctrl_minus_etv1_ctrl",
                            "top1_2b_alt_fingerprint","top1_2b_metadata_last6","top1_2b_all12","etv1_all12"):
            continue
        if not set(g.run_accession).issubset(deciles.columns):
            continue
        controls=g.loc[g.condition.eq("control"),"run_accession"].tolist()
        perturbed=g.loc[g.condition.eq("perturbed"),"run_accession"].tolist()
        names=controls+perturbed
        norm_path=OUT/"public_de_body"/f"{contrast}_normalization.tsv"
        if not norm_path.is_file():
            continue
        norm=pd.read_table(norm_path).set_index("run_accession")
        sizes=norm.filtered_assigned_fragments*norm.norm_factor
        size=sizes.loc[names]/np.exp(np.log(sizes.loc[names]).mean())
        for endpoint,(first_deciles,last_deciles) in ENDS.items():
            if variant=="noclip" and endpoint!="main":
                continue
            first,lfirst=aggregate_region(deciles,annotation,first_deciles)
            last,llast=aggregate_region(deciles,annotation,last_deciles)
            ids=lfirst.index[lfirst.ge(MIN_BP)].intersection(llast.index[llast.ge(MIN_BP)])
            a=first.loc[ids,names]
            b=last.loc[ids,names]
            tx_pan=contrast.removesuffix("_provisional")
            membership=pub.loc[pub.panel.eq(tx_pan)].set_index("gid").direction
            labels=ids.to_series().map(membership).fillna("other_not_listed")
            shared_parent=parent.reindex(ids)
            for prior in (0.,.5,2.):
                if variant=="noclip" and prior!=.5:
                    continue
                if endpoint!="main" and prior!=.5:
                    continue
                with np.errstate(divide="ignore",invalid="ignore"):
                    # This matches parent gradient.py: the common size factor
                    # cancels exactly from the raw distal/proximal log-count ratio.
                    af=np.log2((a+prior)/size)
                    bf=np.log2((b+prior)/size)
                    ratio=bf-af
                finite=np.isfinite(ratio).all(axis=1)
                ratio=ratio.loc[finite]
                af=af.loc[ratio.index]
                bf=bf.loc[ratio.index]
                d=ratio[perturbed].mean(axis=1)-ratio[controls].mean(axis=1)
                f1=af[perturbed].mean(axis=1)-af[controls].mean(axis=1)
                f2=bf[perturbed].mean(axis=1)-bf[controls].mean(axis=1)
                assert np.allclose(d,f2-f1)
                tvalue=np.log2((total.loc[ratio.index,names]+prior)/size)
                ftotal=tvalue[perturbed].mean(axis=1)-tvalue[controls].mean(axis=1)
                estimate=ttest_ind(ratio[perturbed],ratio[controls],axis=1,equal_var=False)
                q=np.full(len(d),np.nan)
                good=np.isfinite(estimate.pvalue)
                if good.any():
                    q[good]=multipletests(estimate.pvalue[good],method="fdr_bh")[1]
                table=pd.DataFrame(dict(gid=d.index,contrast=contrast,ends=endpoint,prior=prior,
                    bp_first=lfirst.loc[d.index],bp_last=llast.loc[d.index],
                    mean_first=a.loc[d.index].mean(axis=1),mean_last=b.loc[d.index].mean(axis=1),
                    ctrl_first=a.loc[d.index,controls].mean(axis=1),ctrl_last=b.loc[d.index,controls].mean(axis=1),
                    intronic_ratio=d,intronic_first=f1,intronic_last=f2,intronic_total=ftotal,
                    pvalue=estimate.pvalue,qvalue=q)).reset_index(drop=True)
                table=table.merge(gene_ann[["chrom","start","end","biotype","overlap_other_gene"]],
                                  left_on="gid",right_index=True,validate="one_to_one")
                table["parent_main"]=table.gid.map(parent["main"]).eq(True)
                table["parent_panel"]=table.gid.map(parent.panel)
                table["published_direction"]=table.gid.map(membership).fillna("other_not_listed")
                table["measured"]=table.mean_first.ge(10)&table.mean_last.ge(10)
                if endpoint=="main" and prior==.5:
                    gene_results.append(table)
                    primary_ratios[contrast]=ratio
                    primary_groups[contrast]=(controls,perturbed,set(table.loc[table.measured&table.parent_main,"gid"]))
                for threshold in (3,10,25,50,100):
                    if variant=="noclip" and threshold!=10:
                        continue
                    if endpoint!="main" or prior!=.5:
                        if threshold!=10:
                            continue
                    for basis in ("all_samples","control_only"):
                        if basis=="control_only" and (endpoint!="main" or prior!=.5 or threshold!=10):
                            continue
                        strong=(table.mean_first.ge(threshold)&table.mean_last.ge(threshold) if basis=="all_samples" else
                                table.ctrl_first.ge(threshold)&table.ctrl_last.ge(threshold))
                        long=(table.end-table.start>=100000)&table.biotype.eq("protein_coding")
                        parent_main=table.parent_main
                        groups={"all_long":long,"parent_main":parent_main,
                                "parent_secondary":parent_main&table.parent_panel.eq("other"),
                                "parent_Brd":parent_main&table.parent_panel.eq("Brd"),
                                "parent_Etv":parent_main&table.parent_panel.eq("Etv"),
                                "parent_Etv_up":parent_main&table.parent_panel.eq("Etv_up"),
                                "published_loss":long&table.published_direction.eq("loss"),
                                "published_gain":long&table.published_direction.eq("gain"),
                                "other_not_listed":long&table.published_direction.eq("other_not_listed")}
                        for group,keep in groups.items():
                            keys=table.loc[strong&keep,"gid"]
                            if len(keys)<3:
                                continue
                            for measure,matrix in [("ratio",ratio),("first",af),("last",bf),("total",tvalue)]:
                                score=matrix.loc[keys].mean(axis=0)
                                library_results.append(dict(contrast=contrast,ends=endpoint,prior=prior,
                                    threshold=threshold,threshold_basis=basis,group=group,metric=measure,
                                    n_genes=len(keys),**compare(score[perturbed],score[controls])))
    names=[name for name in ("etv1","top1_2b") if name in primary_ratios]
    if len(names)==2:
        a0,a1,s1=primary_groups[names[0]]
        b0,b1,s2=primary_groups[names[1]]
        common=s1&s2
        if common:
            score_a=primary_ratios[names[0]].loc[sorted(common)].mean(axis=0)
            score_b=primary_ratios[names[1]].loc[sorted(common)].mean(axis=0)
            direct.append(dict(contrast="etv1_minus_top1_2b",panel="parent_main",n_genes=len(common),
                               **shared_difference(score_a,score_b,a0,a1,b0,b1)))
    if gene_results:
        pd.concat(gene_results,ignore_index=True).to_csv(OUT/f"raw_fans_gene_gradients{suffix}.tsv.gz",sep="\t",index=False)
        pd.DataFrame(library_results).to_csv(OUT/f"raw_fans_library_gradients{suffix}.tsv",sep="\t",index=False)
        if direct:
            pd.DataFrame(direct).to_csv(OUT/f"raw_fans_gradient_direct{suffix}.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
