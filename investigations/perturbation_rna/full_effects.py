#!/usr/bin/env python
# research/investigations/perturbation_rna/full_effects.py
"""Unselected, common-gene RNA associations and cross-study biological-library scores."""
from pathlib import Path
import argparse
import itertools
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr,t
import statsmodels.api as sm
from normal_links import input_effects,pearson_block_interval,FEATURES,AUTOSOMES,category_design
from sample_scores import library_inputs,evaluate
from normal_scores import adult_salmon_libraries
from shared_control_difference import difference as shared_difference

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
RNG=np.random.default_rng(56481)
PRIMARY=("etv1","top1_2b","brd4")


def effect_tables(directory):
    result={}
    for path in directory.glob("*_effects.tsv.gz"):
        name=path.name.removesuffix("_effects.tsv.gz")
        assert name not in result
        frame=pd.read_table(path)
        frame["gid"]=frame.gene_id.str.split(".").str[0]
        assert frame.gid.is_unique
        result[name]=frame
    if not result:
        raise RuntimeError(f"No completed fits in {directory}")
    return result


def correlation_metrics(effects,tables):
    correlations=[]
    directions=[]
    overlap=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz")[["gene_id_unversioned","overlap_other_gene"]].rename(columns={"gene_id_unversioned":"gid"})
    for stage,b in effects.groupby("stage"):
        b=b.loc[b.chrom.isin(AUTOSOMES)&b.biotype.eq("protein_coding")&b.bap1.notna()].merge(overlap,on="gid",validate="one_to_one")
        for panel,external in tables.items():
            for method,field in [("edgeR_LRT","logFC"),("logCPM_difference","mean_logCPM_difference")]:
                x=external[["gid",field,"control_CPM","perturbed_CPM","FDR"]].rename(columns={field:"normal"})
                frame=b.merge(x,on="gid",validate="one_to_one")
                for min_base,min_cpm,long_only,clean in itertools.product((10,50),(1,5),(False,True),(False,True)):
                    select=frame.baseline.ge(min_base)&frame.control_CPM.ge(min_cpm)&frame.normal.notna()
                    if long_only:
                        select &= frame.length.ge(100000)
                    if clean:
                        select &= ~frame.overlap_other_gene
                    subset=frame.loc[select].copy()
                    if len(subset)<10:
                        continue
                    a=subset.normal;bap=subset.bap1
                    lo,hi,slo,shi=pearson_block_interval(subset)
                    correlations.append(dict(stage=stage,panel=panel,method=method,min_bap1=min_base,
                        min_external_cpm=min_cpm,long_only=long_only,exclude_overlaps=clean,n=len(subset),
                        pearson=pearsonr(a,bap).statistic,ci_low=lo,ci_high=hi,
                        spearman=spearmanr(a,bap).statistic,slope=np.polyfit(a,bap,1)[0],
                        slope_low=slo,slope_high=shi))
                    if method!="edgeR_LRT" or min_base!=10 or min_cpm!=1:
                        continue
                    for effect_bin,keep in [("external_loss",a.le(-.585)),("external_gain",a.ge(.585)),
                                            ("external_weak",a.abs().lt(.1))]:
                        selected=subset.loc[keep]
                        y=selected.bap1
                        sign=-1 if effect_bin=="external_loss" else 1
                        directions.append(dict(stage=stage,panel=panel,long_only=long_only,exclude_overlaps=clean,
                            effect_bin=effect_bin,n=len(selected),mean_bap1=y.mean(),median_bap1=y.median(),
                            n_bap1_down=int(y.lt(0).sum()),n_bap1_up=int(y.gt(0).sum()),
                            n_bap1_down_large=int(y.le(-.25).sum()),n_bap1_up_large=int(y.ge(.25).sum()),
                            n_bap1_nearzero=int(y.abs().lt(.1).sum()),
                            n_external_q01=int(selected.FDR.lt(.01).sum())))
    return pd.DataFrame(correlations),pd.DataFrame(directions)


def publisher_checks(tables):
    pub=pd.read_table(OUT/"published_gene_sets_verified.tsv")
    out=[]
    overlap=pd.read_table(OUT/"coverage_gene_annotation.tsv.gz")[["gene_id_unversioned","overlap_other_gene"]].rename(columns={"gene_id_unversioned":"gid"})
    for panel,frame in tables.items():
        source=panel.removesuffix("_provisional")
        if source in ("top1_2b_alt_fingerprint","top1_2b_metadata_last6","top1_2b_all12"):
            source="top1_2b"
        if source=="etv1_all12":
            source="etv1"
        if source not in PRIMARY:
            continue
        genes=pub.loc[pub.panel.eq(source)].dropna(subset=["published_effect"])
        joined=genes.merge(frame,on="gid",validate="one_to_one").merge(overlap,on="gid",how="left",validate="one_to_one")
        for subset,g in [("all_tested",joined),("control_CPM_ge1",joined.loc[joined.control_CPM.ge(1)]),
                         ("control_CPM_ge1_nonoverlap",joined.loc[joined.control_CPM.ge(1)&joined.overlap_other_gene.eq(False)])]:
            if len(g)<5:
                continue
            a=g.published_effect;b=g.logFC
            out.append(dict(panel=panel,subset=subset,n_published_genes=len(genes),n_common=len(g),
                            pearson=pearsonr(a,b).statistic,spearman=spearmanr(a,b).statistic,
                            sign_agreement=float((np.sign(a)==np.sign(b)).mean()),
                            median_abs_difference=float(np.median(np.abs(a-b))),
                            n_reprocessed_LRT_q01=int(g.FDR.lt(.01).sum()),
                            n_reprocessed_QL_q01=int(g.QL_FDR.lt(.01).sum())))
    return pd.DataFrame(out)


def bootstrap_difference(frame,first,second):
    values=frame[["bap1",first,second,"block"]]
    grouped=[g.iloc[:,:3].to_numpy() for _,g in values.groupby("block",sort=False)]
    n=len(grouped)
    moments=[]
    for _ in range(1000):
        ix=RNG.integers(0,n,n)
        data=np.concatenate([grouped[j] for j in ix])
        r=np.corrcoef(data.T)
        moments.append(r[0,1]-r[0,2])
    return np.quantile(moments,[.025,.975])


def residualized(frame,columns,design):
    x=design.to_numpy(dtype=float)
    y=frame[columns].to_numpy(dtype=float)
    residual=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
    out=pd.DataFrame(residual,index=frame.index,columns=columns)
    out["block"]=frame.block
    return out


def predict_holdout(design,outcome,chromosomes):
    x=design.to_numpy(dtype=float)
    y=outcome.to_numpy(dtype=float)
    pred=np.full(len(y),np.nan)
    for chrom in np.unique(chromosomes):
        test=np.asarray(chromosomes==chrom)
        fit=np.linalg.lstsq(x[~test],y[~test],rcond=None)[0]
        pred[test]=x[test]@fit
    assert np.isfinite(pred).all()
    return pred,float(1-((y-pred)**2).sum()/((y-y.mean())**2).sum())


def make_joint(effects,tables,include_trap_development=False):
    panels=[panel for panel in PRIMARY if panel in tables]
    if len(panels)<2:
        return pd.DataFrame(),[]
    ref=pd.read_table(OUT/"sepp_gene_reference.tsv.gz")
    normal=[f"{feature}_logFC" for feature in FEATURES]
    spec=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
    all_data=[]
    for stage,b in effects.groupby("stage"):
        frame=b.loc[b.chrom.isin(AUTOSOMES)&b.biotype.eq("protein_coding")&b.bap1.notna()&b.baseline.ge(10)].copy()
        for panel in panels:
            columns={"logFC":panel,"control_CPM":panel+"_baseline","FDR":panel+"_q"}
            source=tables[panel][["gid",*columns]].rename(columns=columns)
            frame=frame.merge(source,on="gid",validate="one_to_one")
            frame=frame.loc[frame[panel+"_baseline"].ge(1)]
        frame=frame.merge(ref[["gid",*normal,*spec]],on="gid",validate="one_to_one")
        required=panels+normal+spec
        if include_trap_development:
            if "trap_d8_vs_d4" not in tables:
                raise RuntimeError("Requested raw normal sync-TRAP development contrast is unavailable")
            trap=tables["trap_d8_vs_d4"][["gid","logFC","control_CPM"]].rename(
                columns={"logFC":"normalTRAP","control_CPM":"normalTRAP_baseline"})
            frame=frame.merge(trap,on="gid",validate="one_to_one")
            frame=frame.loc[frame.normalTRAP_baseline.ge(1)]
            required=required+["normalTRAP"]
        frame=frame.dropna(subset=required).reset_index(drop=True)
        all_data.append(frame)
    return pd.concat(all_data,ignore_index=True),panels


def joint_models(joint,panels):
    correlations=[]
    prediction_rows=[]
    coefficients=[]
    weights=[]
    for stage,all_data in joint.groupby("stage"):
        for length_group in ("all",">=100kb"):
            frame=all_data.loc[all_data.length.ge(100000) if length_group!="all" else
                                np.ones(len(all_data),dtype=bool)].reset_index(drop=True)
            if len(frame)<20:
                continue
            base=category_design(frame)
            for panel in panels:
                base[panel+"_baseline"]=np.log2(frame[panel+"_baseline"]+1)
            base=sm.add_constant(base)
            normal_features=[f"{x}_logFC" for x in FEATURES]
            if "normalTRAP" in frame.columns:
                normal_features.append("normalTRAP")
                base["normalTRAP_baseline"]=np.log2(frame.normalTRAP_baseline+1)
            spec_features=["P7_all_GC_specificity","P14_all_GC_specificity","adult_GC_defined_specificity"]
            adjusted=pd.concat([base,frame[normal_features+spec_features]],axis=1)
            for name,X in [("base",base),("normal_specificity",adjusted)]:
                values=residualized(frame,["bap1",*panels],X)
                for a,b in itertools.combinations(panels,2):
                    r1=pearsonr(values.bap1,values[a]).statistic
                    r2=pearsonr(values.bap1,values[b]).statistic
                    low,high=bootstrap_difference(values,a,b)
                    correlations.append(dict(stage=stage,length_group=length_group,model=name,
                        pair=a+"_minus_"+b,n=len(values),pearson_first=r1,pearson_second=r2,
                        difference=r1-r2,ci_low=low,ci_high=high))
            # Compare predictive increments on held-out chromosomes.
            models=[("baseline",base),("normal_specificity",adjusted)]
            for panel in panels:
                models.append(("base_plus_"+panel,pd.concat([base,frame[[panel]]],axis=1)))
                models.append(("adjusted_plus_"+panel,pd.concat([adjusted,frame[[panel]]],axis=1)))
            models.append(("adjusted_plus_all",pd.concat([adjusted,frame[panels]],axis=1)))
            for panel in panels:
                others=[p for p in panels if p!=panel]
                models.append(("adjusted_without_"+panel,pd.concat([adjusted,frame[others]],axis=1)))
            for label,X in models:
                pred,r2=predict_holdout(X,frame.bap1,frame.chrom)
                prediction_rows.append(dict(stage=stage,length_group=length_group,model=label,n=len(frame),
                    heldout_r2=r2,heldout_pearson=pearsonr(frame.bap1,pred).statistic))
            if length_group=="all":
                fit=sm.OLS(frame.bap1,pd.concat([adjusted,frame[panels]],axis=1)).fit(
                    cov_type="cluster",cov_kwds={"groups":frame.block})
                for panel in panels:
                    low,high=fit.conf_int().loc[panel]
                    coefficients.append(dict(stage=stage,panel=panel,n=len(frame),
                        beta=fit.params[panel],ci_low=low,ci_high=high))
                values=residualized(frame,["bap1",*panels],adjusted)
                values["gid"]=frame.gid
                values["stage"]=stage
                weights.append(values)
    return (pd.DataFrame(correlations),pd.DataFrame(prediction_rows),
            pd.DataFrame(coefficients),pd.concat(weights,ignore_index=True))


def norm_weight(series):
    result=series-series.mean()
    if result.abs().sum()==0:
        raise RuntimeError("No variation in signature weights")
    return result/result.abs().sum()


def external_score_estimate(data,group):
    x=data[group.condition.eq("perturbed").to_numpy()]
    y=data[group.condition.eq("control").to_numpy()]
    variance_a=x.var(ddof=1)/len(x)
    variance_b=y.var(ddof=1)/len(y)
    se=np.sqrt(variance_a+variance_b)
    dof=(variance_a+variance_b)**2/(variance_a**2/(len(x)-1)+variance_b**2/(len(y)-1))
    est=x.mean()-y.mean()
    half=t.ppf(.975,dof)*se
    return dict(effect=est,ci_low=est-half,ci_high=est+half,n_perturbed=len(x),n_control=len(y))


def external_direct_estimate(a,b):
    # Contrast of two perturbation-minus-control sample scores, conditional
    # on the same Bap1-derived gene weights. Called only for disjoint libraries.
    a1,a0=a
    b1,b0=b
    groups=[a1,a0,b1,b0]
    vars=np.array([x.var(ddof=1)/len(x) for x in groups])
    se=np.sqrt(vars.sum())
    dof=vars.sum()**2/np.sum(vars*vars/np.array([len(x)-1 for x in groups]))
    effect=a1.mean()-a0.mean()-b1.mean()+b0.mean()
    width=t.ppf(.975,dof)*se
    return dict(effect=effect,ci_low=effect-width,ci_high=effect+width)


def library_scores(weights,panels,directory):
    bap_rows=[]
    external_rows=[]
    direct_rows=[]
    all_meta=pd.read_table(OUT/"public_contrast_membership.tsv")
    count_name=("body_counts_body.tsv.gz" if directory.name.startswith("public_de_body") else
                "body_counts_introns.tsv.gz" if directory.name.startswith("public_de_introns") else
                "star_counts_primary.tsv.gz")
    raw=pd.read_table(OUT/count_name,index_col="gene_id")
    raw.index=raw.index.str.split(".").str[0]
    assert raw.index.is_unique
    common_cpm=np.log2(1e6*raw/raw.sum(axis=0)+.25)
    for stage,w in weights.groupby("stage"):
        w=w.set_index("gid")
        counts,meta=adult_salmon_libraries() if stage=="adult_salmon" else library_inputs(stage)
        ids=w.index.intersection(counts.index)
        logcounts=np.log2(counts.loc[ids]+1)
        scores={}
        for panel in panels:
            weights_panel=norm_weight(w.loc[ids,panel])
            score=logcounts.T@weights_panel
            scores[panel]=score
            bap_rows.append(dict(stage=stage,panel=panel,contrast_type="continuous_external_signature",
                n_genes=len(ids),**evaluate(score,meta)))
        for a,b in itertools.combinations(panels,2):
            bap_rows.append(dict(stage=stage,panel=a+"_minus_"+b,contrast_type="direct_signature_difference",
                n_genes=len(ids),**evaluate(scores[a]-scores[b],meta)))
        # Independent biological replicate estimates in the perturbation data
        # conditional on the Bap1 effect weights (normal/GC-specificity adjusted).
        external_scores={}
        for panel in panels:
            path=directory/f"{panel}_logCPM.tsv.gz"
            if not path.is_file():
                continue
            x=pd.read_table(path)
            x["gid"]=x.gene_id.str.split(".").str[0]
            x=x.set_index("gid").drop(columns="gene_id")
            ids=w.index.intersection(x.index)
            data=x.loc[ids]
            ww=norm_weight(w.loc[ids,"bap1"])
            score=data.T@ww
            group=all_meta.loc[all_meta.contrast.eq(panel)].set_index("run_accession").loc[score.index]
            external_rows.append(dict(stage=stage,panel=panel,n_genes=len(ids),
                **external_score_estimate(score.to_numpy(),group)))
            external_scores[panel]=(score,group)
        for a,b in itertools.combinations(panels,2):
            if a not in external_scores or b not in external_scores:
                continue
            x,xmeta=external_scores[a]
            z,zmeta=external_scores[b]
            x1=xmeta.index[xmeta.condition.eq("perturbed")].tolist();x0=xmeta.index[xmeta.condition.eq("control")].tolist()
            z1=zmeta.index[zmeta.condition.eq("perturbed")].tolist();z0=zmeta.index[zmeta.condition.eq("control")].tolist()
            shared=set(x0)&set(z0)
            if not shared:
                direct_rows.append(dict(stage=stage,panel=a+"_minus_"+b,n_genes=len(w),
                    same_assay=("brd4" not in (a,b)),normalization="contrast_TMM",n_shared_control=0,
                    n_control_a=len(x0),n_control_b=len(z0),n_treated_a=len(x1),n_treated_b=len(z1),
                    **external_direct_estimate((x[x1],x[x0]),(z[z1],z[z0]))))
            # Common fixed library CPM ensures that a shared control has the
            # identical score in both contrasts and cancels when equally weighted.
            ids=w.index.intersection(common_cpm.index)
            score=common_cpm.loc[ids,sorted(set(x0+x1+z0+z1))].T@norm_weight(w.loc[ids,"bap1"])
            direct_rows.append(dict(stage=stage,panel=a+"_minus_"+b,n_genes=len(ids),
                same_assay=("brd4" not in (a,b)),normalization="common_library_CPM",
                **shared_difference(score,score,x0,x1,z0,z1)))
    return pd.DataFrame(bap_rows),pd.DataFrame(external_rows),pd.DataFrame(direct_rows)


def split_half(directory,panels):
    all_meta=pd.read_table(OUT/"public_contrast_membership.tsv")
    rows=[]
    for panel in panels:
        x=pd.read_table(directory/f"{panel}_logCPM.tsv.gz").set_index("gene_id")
        meta=all_meta.loc[all_meta.contrast.eq(panel)]
        a=meta.loc[meta.condition.eq("control"),"run_accession"].tolist()
        b=meta.loc[meta.condition.eq("perturbed"),"run_accession"].tolist()
        if min(len(a),len(b))<4:
            continue
        # Split independent biological libraries within each condition. TMM
        # factors come from the complete contrast, so this is descriptive
        # reliability rather than exact independent-model replication.
        for strategy in ("natural_half","equal3_per_condition"):
            if strategy=="equal3_per_condition" and min(len(a),len(b))<6:
                continue
            for iteration in range(100):
                order_a=RNG.permutation(a)
                order_b=RNG.permutation(b)
                if strategy=="natural_half":
                    a1,a2=order_a[:len(a)//2],order_a[len(a)//2:]
                    b1,b2=order_b[:len(b)//2],order_b[len(b)//2:]
                else:
                    a1,a2=order_a[:3],order_a[3:6]
                    b1,b2=order_b[:3],order_b[3:6]
                e1=x[list(b1)].mean(axis=1)-x[list(a1)].mean(axis=1)
                e2=x[list(b2)].mean(axis=1)-x[list(a2)].mean(axis=1)
                rows.append(dict(panel=panel,strategy=strategy,iteration=iteration,n_genes=len(x),
                                 split_pearson=pearsonr(e1,e2).statistic,
                                 split_spearman=spearmanr(e1,e2).statistic))
    return pd.DataFrame(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure",choices=["exon","body","introns"],default="exon")
    parser.add_argument("--include-trap-development",action="store_true")
    parser.add_argument("--nominal-block",action="store_true")
    args=parser.parse_args()
    directory_name="public_de" if args.measure=="exon" else "public_de_"+args.measure
    if args.nominal_block:
        directory_name+="_nominal_block"
    directory=OUT/directory_name
    tag=args.measure+("_with_trap_development" if args.include_trap_development else "")
    if args.nominal_block:
        tag+="_nominal_block"
    tables=effect_tables(directory)
    effects,_=input_effects()
    correlations,directions=correlation_metrics(effects,tables)
    correlations.to_csv(OUT/f"full_{tag}_bap1_correlations.tsv",sep="\t",index=False)
    directions.to_csv(OUT/f"full_{tag}_bap1_directions.tsv",sep="\t",index=False)
    publisher_checks(tables).to_csv(OUT/f"full_{tag}_publisher_agreement.tsv",sep="\t",index=False)
    joint,panels=make_joint(effects,tables,args.include_trap_development)
    if len(panels)>=2:
        joint.to_csv(OUT/f"full_{tag}_joint_gene_effects.tsv.gz",sep="\t",index=False)
        c,p,k,w=joint_models(joint,panels)
        c.to_csv(OUT/f"full_{tag}_partial_correlations.tsv",sep="\t",index=False)
        p.to_csv(OUT/f"full_{tag}_heldout_prediction.tsv",sep="\t",index=False)
        k.to_csv(OUT/f"full_{tag}_regression_coefficients.tsv",sep="\t",index=False)
        w.to_csv(OUT/f"full_{tag}_residual_weights.tsv.gz",sep="\t",index=False)
        a,b,d=library_scores(w,panels,directory)
        a.to_csv(OUT/f"full_{tag}_bap1_library_signatures.tsv",sep="\t",index=False)
        b.to_csv(OUT/f"full_{tag}_external_library_signatures.tsv",sep="\t",index=False)
        d.to_csv(OUT/f"full_{tag}_external_direct_signatures.tsv",sep="\t",index=False)
        split_half(directory,panels).to_csv(OUT/f"full_{tag}_split_reliability.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
