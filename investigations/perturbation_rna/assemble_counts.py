#!/usr/bin/env python
# research/investigations/perturbation_rna/assemble_counts.py
"""Assemble completed STAR counts, inspect strand orientation, match publisher columns."""
from pathlib import Path
import hashlib
import itertools
import json
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import pearsonr, spearmanr

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
RNA = HERE.parent / "rna/tables"
ZHAO = HERE.parent / "nuclear/results"


def completed():
    manifest = pd.read_table(OUT/"sample_manifest.tsv")
    extra = OUT / "sample_manifest_background.tsv"
    if extra.is_file():
        manifest = pd.concat([manifest,pd.read_table(extra)],ignore_index=True)
    assert manifest.run_accession.is_unique
    results=[]
    tab_by_strand={1:[],2:[],3:[]}
    for row in manifest.itertuples(index=False):
        folder = OUT/"star"/row.run_accession
        marker = folder/"complete.json"
        if not marker.is_file():
            continue
        value = json.loads(marker.read_text())
        for name,hash in value["sha256"].items():
            with (folder/name).open("rb") as handle:
                assert hashlib.file_digest(handle,"sha256").hexdigest()==hash
        table = pd.read_table(folder/"ReadsPerGene.out.tab",header=None).iloc[4:].set_index(0)
        for column in (1,2,3):
            array=table[column].rename(row.run_accession)
            tab_by_strand[column].append(array)
        item = dict(run_accession=row.run_accession, assay=row.assay, condition=row.condition,
                    rep=row.rep, source=value["route"], **value["star_stats"],
                    assigned_unstranded=value["assigned_unstranded"],
                    assigned_R1sense=value["assigned_R1sense"],
                    assigned_R2sense=value["assigned_R2sense"])
        item["strand_ratio_R2_to_R1"] = item["assigned_R2sense"]/item["assigned_R1sense"]
        if value.get("full_qc") is not None:
            item.update({"Q30_R1":value["full_qc"]["Q30_R1"],
                         "Q30_R2":value["full_qc"]["Q30_R2"],
                         "bases_R1":value["full_qc"]["bases_R1"],
                         "bases_R2":value["full_qc"]["bases_R2"]})
        results.append(item)
    if not results:
        raise RuntimeError("No completed alignment")
    qc=pd.DataFrame(results)
    qc.to_csv(OUT/"public_alignment_qc.tsv",sep="\t",index=False)
    mats={col:pd.concat(arrays,axis=1) for col,arrays in tab_by_strand.items()}
    for mat in mats.values():
        assert mat.notna().all().all() and mat.index.is_unique
    for col,mat in mats.items():
        label={1:"unstranded",2:"R1sense",3:"R2sense"}[col]
        mat.rename_axis("gene_id").to_csv(OUT/f"star_counts_{label}.tsv.gz",sep="\t")
    matrix=[]
    orientation=[]
    qc["orientation_group"] = np.where(qc.assay.eq("TRAP_background"),
                                       qc.assay+"_"+qc.condition,qc.assay)
    for assay, group in qc.groupby("orientation_group"):
        ratio=group.strand_ratio_R2_to_R1
        print(assay, len(group), ratio.min(), ratio.median(),ratio.max(),flush=True)
        if (ratio>3).all():
            column=3
        elif (ratio<1/3).all():
            column=2
        elif (ratio.between(0.5,2)).all():
            column=1
        else:
            raise RuntimeError(f"Mixed library orientation: {assay}")
        matrix.append(mats[column][group.run_accession])
        orientation.append(dict(assay=assay,star_column=column,n_samples=len(group),
                                strand_ratio_R2_to_R1_min=ratio.min(),
                                median=ratio.median(),max=ratio.max()))
    pd.DataFrame(orientation).to_csv(OUT/"orientation.tsv",sep="\t",index=False)
    mat=pd.concat(matrix,axis=1)
    mat.rename_axis("gene_id").to_csv(OUT/"star_counts_primary.tsv.gz",sep="\t")
    return mat,qc


def residual_correlations(a,b):
    """Pearson correlations between two sets of sample-wise gene residuals."""
    a=a-a.mean(axis=1,keepdims=True)
    b=b-b.mean(axis=1,keepdims=True)
    a=a-a.mean(axis=0,keepdims=True)
    b=b-b.mean(axis=0,keepdims=True)
    norm=np.sqrt((a*a).sum(axis=0))[:,None]*np.sqrt((b*b).sum(axis=0))[None,:]
    return a.T@b/norm


def match_panel(panel, raw, published, trans, qc, selection):
    comparison="TRAP_KD" if panel=="brd4" else "FANS"
    group=qc.loc[qc.assay.eq(comparison)]
    sub=published.loc[published.perturbation.eq(panel)].copy()
    sub=sub.merge(trans,on="tx",how="inner",validate="many_to_one")
    # Count actual published sample columns rather than inferring from row summaries.
    ctrl_cols=[f"ctrl{i}" for i in range(1,8) if sub[f"ctrl{i}"].notna().all()]
    kd_cols=[f"perturbed{i}" for i in range(1,12) if sub[f"perturbed{i}"].notna().all()]
    for sel in (ctrl_cols,kd_cols):
        assert len(sel)>=6
    controls=group.loc[group.condition.eq("ctrl")].sort_values("rep")
    treated=group.loc[group.condition.eq(panel)].sort_values("rep")
    if len(controls)<len(ctrl_cols) or len(treated)!=len(kd_cols):
        return None,None,None
    fully_available=(len(controls)==(7 if panel=="brd4" else 12))
    if selection=="single_annotated_tx":
        sub=sub.loc[sub.annotated_n_tx.eq(1)]
    elif selection=="single_reported_tx":
        sub=sub.loc[~sub.gene_id.duplicated(keep=False)]
    elif selection!="all_genes":
        raise ValueError(selection)
    numeric=ctrl_cols+kd_cols+["logFC"]
    pub=sub.groupby("gene_id")[numeric].mean()
    common=pub.index.intersection(raw.index)
    pub=pub.loc[common]
    log=raw.loc[common]
    # Require enough control abundance for a reliable within-control fingerprint.
    detected=(pub[ctrl_cols].mean(axis=1)>-1.0) & (log[controls.run_accession].mean(axis=1)>-1.0)
    pub=pub.loc[detected]
    log=log.loc[detected]
    if len(pub)<5:
        return None,None,None
    published_ctrl=pub[ctrl_cols].to_numpy()
    raw_ctrl=log[controls.run_accession].to_numpy()
    candidates=[]
    for subset in itertools.combinations(range(raw_ctrl.shape[1]),len(ctrl_cols)):
        mat=residual_correlations(published_ctrl,raw_ctrl[:,subset])
        if not np.isfinite(mat).all():
            continue
        i,j=linear_sum_assignment(-mat)
        score=float(mat[i,j].mean())
        candidates.append((score,subset,j,mat[i,j]))
    candidates.sort(key=lambda row:row[0],reverse=True)
    assert candidates
    best=candidates[0]
    best_names=[controls.iloc[best[1][int(j)]].run_accession for j in best[2]]
    kdmat=residual_correlations(pub[kd_cols].to_numpy(),log[treated.run_accession].to_numpy())
    ii,jj=linear_sum_assignment(-kdmat)
    kdnames=treated.iloc[jj].run_accession.tolist()
    scores=[]
    for published_label,run_id,score in zip(ctrl_cols,best_names,best[3]):
        scores.append(dict(panel=panel,selection=selection,published_column=published_label,
                           accession=run_id,residual_correlation=score))
    for label,run_id,score in zip(kd_cols,kdnames,kdmat[ii,jj]):
        scores.append(dict(panel=panel,selection=selection,published_column=label,
                           accession=run_id,residual_correlation=score))
    summary=dict(panel=panel,selection=selection,n_genes=len(pub),all_controls_complete=fully_available,controls=";".join(best_names),
                 treated=";".join(kdnames),mean_control_corr=best[0],
                 second_subset_score=candidates[1][0] if len(candidates)>1 else np.nan,
                 mean_treated_corr=kdmat[ii,jj].mean())
    match_effect=log[kdnames].mean(axis=1)-log[best_names].mean(axis=1)
    effect_check=pub[["logFC"]].join(match_effect.rename("reprocessed_log_cpm_effect"))
    effect_check["panel"]=panel
    effect_check["selection"]=selection
    summary["effect_pearson"]=pearsonr(effect_check.logFC,effect_check.reprocessed_log_cpm_effect).statistic
    summary["effect_spearman"]=spearmanr(effect_check.logFC,effect_check.reprocessed_log_cpm_effect).statistic
    summary["effect_sign_agreement"]=np.mean(np.sign(effect_check.logFC)==np.sign(effect_check.reprocessed_log_cpm_effect))
    effect_check=effect_check.reset_index()
    return summary,scores,effect_check


def run_fingerprints(mat,qc,pub,tx,suffix=""):
    qc=qc.loc[qc.run_accession.isin(mat.columns)]
    counts_per_million=1e6*mat/mat.sum(axis=0)
    raw=np.log2(counts_per_million+.25)
    summaries=[]
    matches=[]
    effects=[]
    for panel in ("etv1","top1_2b","brd4"):
        for selection in ("all_genes","single_reported_tx","single_annotated_tx"):
            summary,match,effect=match_panel(panel,raw,pub,tx,qc,selection)
            if summary is not None:
                summaries.append(summary)
                matches.extend(match)
                effects.append(effect)
    if summaries:
        pd.DataFrame(summaries).to_csv(OUT/f"published_fingerprint_summary{suffix}.tsv",sep="\t",index=False)
        pd.DataFrame(matches).to_csv(OUT/f"published_fingerprint_samples{suffix}.tsv",sep="\t",index=False)
        pd.concat(effects).to_csv(OUT/f"published_fingerprint_effects{suffix}.tsv.gz",sep="\t",index=False)


def main():
    mat,qc=completed()
    # Keep versioned identifiers for direct mapping to GENCODE M10.
    pub=pd.read_table(ZHAO/"perturbed_transcripts.tsv.gz")
    old_tx=pd.read_table(RNA/"gencode_vM10_transcript_gene.tsv")
    old_tx["tx"]=old_tx.transcript_id.str.split(".").str[0]
    assert old_tx.tx.is_unique
    crosswalk=pd.read_table(OUT/"published_transcript_crosswalk.tsv.gz")
    verified=crosswalk.loc[crosswalk.panel_type.eq("supplement_table3")&crosswalk.verified_gid.notna(),
                           ["tx","verified_gid"]].drop_duplicates()
    assert verified.tx.is_unique
    annotation=pd.read_table(RNA/"gencode_vM10_genes_bed_coordinates.tsv")
    verified=verified.merge(annotation[["gene_id","gene_id_unversioned"]],left_on="verified_gid",
                             right_on="gene_id_unversioned",validate="many_to_one")
    # Use the full M10 annotation to count annotated transcripts per gene.
    annotated_counts=old_tx.groupby("gene_id").size()
    verified["annotated_n_tx"]=verified.gene_id.map(annotated_counts)
    old_tx["annotated_n_tx"]=old_tx.gene_id.map(annotated_counts)
    tx=verified[["tx","gene_id","annotated_n_tx"]]
    run_fingerprints(mat,qc,pub,tx)
    body_path=OUT/"body_counts_body.tsv.gz"
    if body_path.is_file():
        body=pd.read_table(body_path,index_col="gene_id")
        run_fingerprints(body,qc,pub,tx,"_body")


if __name__=="__main__":
    main()
