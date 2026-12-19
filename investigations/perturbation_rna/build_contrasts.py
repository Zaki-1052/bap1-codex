#!/usr/bin/env python
# research/investigations/perturbation_rna/build_contrasts.py
"""Create explicit public contrast membership after inspecting sample fingerprints."""
from pathlib import Path
import argparse
import pandas as pd

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--confirm",nargs="+",choices=["etv1","top1_2b","brd4"],required=True)
    parser.add_argument("--allow-provisional",action="store_true")
    args=parser.parse_args()
    meta=pd.read_table(OUT/"sample_manifest.tsv")
    extra=OUT/"sample_manifest_background.tsv"
    if extra.exists():
        meta=pd.concat([meta,pd.read_table(extra)],ignore_index=True)
    done=set(pd.read_table(OUT/"public_alignment_qc.tsv").run_accession)
    scores=pd.read_table(OUT/"published_fingerprint_summary.tsv")
    body_path=OUT/"published_fingerprint_summary_body.tsv"
    body_scores=pd.read_table(body_path) if body_path.is_file() else pd.DataFrame()
    records=[]
    contrasts={}
    def pooled_mixture_support(controls):
        path=OUT/"control_panel_ranks.tsv"
        if not path.is_file():
            raise RuntimeError("Top1/2b control-set uncertainty requires the independent pooled coverage mixture check")
        ranks=pd.read_table(path).query("size==6 and rank==1")
        assert len(ranks)==80
        matches=ranks.controls.map(lambda names:set(names.split(";"))==set(controls))
        if not matches.all():
            raise RuntimeError("Top1/2b pooled-coverage control subsets disagree across genome-wide comparisons")
        return "all 80 genome-wide pooled-coverage comparisons select the same six raw controls"
    def add(name,controls,perturbed,reason):
        a=list(controls);b=list(perturbed)
        assert len(a)>=2 and len(b)>=2 and not set(a)&set(b)
        assert len(set(a))==len(a) and len(set(b))==len(b)
        contrasts[name]=(set(a),set(b))
        for condition,accessions in [("control",a),("perturbed",b)]:
            for accession in accessions:
                sample=meta.loc[meta.run_accession.eq(accession)].iloc[0]
                records.append(dict(contrast=name,condition=condition,run_accession=accession,
                                    original_assay=sample.assay,original_condition=sample.condition,rep=sample.rep,
                                    reason=reason))
    for panel in args.confirm:
        exon_group=scores.loc[scores.panel.eq(panel)]
        group=exon_group
        measure="exon"
        if panel!="brd4" and not body_scores.empty:
            candidate=body_scores.loc[body_scores.panel.eq(panel)]
            if not candidate.empty and (candidate.all_controls_complete.all() or
                       not exon_group.all_controls_complete.all()):
                group=candidate
                measure="body"
                body_controls=set(group.loc[group.selection.eq("all_genes"),"controls"].iloc[0].split(";"))
                exon_controls=set(exon_group.loc[exon_group.selection.eq("all_genes"),"controls"].iloc[0].split(";"))
                if body_controls!=exon_controls:
                    raise RuntimeError(f"{panel}: exon/body sample-set fingerprint disagreement")
        chosen=group.loc[group.selection.eq("all_genes")].iloc[0]
        full=bool(chosen.all_controls_complete)
        if not full and not args.allow_provisional:
            raise RuntimeError(f"{panel} control candidate list is incomplete")
        ctrl=chosen.controls.split(";")
        kd=chosen.treated.split(";")
        # Inspect concordance of the group assignment across alternate gene sets.
        mixture_reason=""
        for row in group.itertuples(index=False):
            if set(row.controls.split(";"))!=set(ctrl):
                if panel!="top1_2b" or not full:
                    raise RuntimeError(f"{panel} control-set uncertainty across fingerprint feature sets")
                # The 14/68-gene subset fingerprints are weaker than the full
                # panel. Resolve with the separately quantified unselected
                # pooled-coverage contrasts, and retain the alternate subset.
                mixture_reason=pooled_mixture_support(ctrl)
        assert len(kd)==(11 if panel=="brd4" else 6)
        assert len(ctrl)==(7 if panel=="brd4" else 6)
        short=panel if full else panel+"_provisional"
        reason=f"published logCPM sample fingerprint ({measure})"
        if mixture_reason:
            reason+="; "+mixture_reason
        add(short,ctrl,kd,reason)
        subset=meta.loc[meta.assay.eq("FANS")&meta.condition.eq("ctrl")]
        if panel!="brd4" and len(set(subset.run_accession)&done)==12:
            add(panel+"_all12",subset.run_accession,kd,"all twelve public FANS controls sensitivity")
        if panel=="top1_2b" and mixture_reason:
            alt=group.loc[group.selection.eq("single_reported_tx"),"controls"]
            if len(alt)==1 and set(alt.iloc[0].split(";"))!=set(ctrl):
                add("top1_2b_alt_fingerprint",alt.iloc[0].split(";"),kd,
                    "alternative smaller single-reported-transcript fingerprint control subset")
            last=subset.loc[subset.rep.ge(7),"run_accession"].tolist()
            assert len(last)==6
            if set(last)!=set(ctrl):
                add("top1_2b_metadata_last6",last,kd,"metadata-numbered last six controls sensitivity")
    if {"etv1","top1_2b"}.issubset(contrasts):
        a=contrasts["etv1"][0]
        b=contrasts["top1_2b"][0]
        if len(a-b)>=2 and len(b-a)>=2:
            add("fans_top_ctrl_minus_etv1_ctrl",sorted(a-b),sorted(b-a),
                "control-set heterogeneity comparison")
    # The independent Slc8a1 enhancer KD contrast has two treated libraries
    # and its matched control subset is not established by Supplementary Table 3.
    ctrl=meta.loc[meta.assay.eq("FANS")&meta.condition.eq("ctrl"),"run_accession"]
    slc=meta.loc[meta.assay.eq("FANS")&meta.condition.eq("slc8a1"),"run_accession"]
    if set(ctrl)&done==set(ctrl) and set(slc)&done==set(slc):
        add("slc8a1_all12",ctrl,slc,"all FANS controls, exact experiment control subset unconfirmed")
    trap_normal=meta.loc[meta.assay.eq("TRAP_CD1")]
    if len(trap_normal)==13 and set(trap_normal.run_accession)&done==set(trap_normal.run_accession):
        add("trap_d8_vs_d4",trap_normal.loc[trap_normal.condition.eq("d4"),"run_accession"],
            trap_normal.loc[trap_normal.condition.eq("d8"),"run_accession"],
            "independent CD1 normal sync-TRAP development")
    background=meta.loc[meta.assay.eq("TRAP_background")]
    if len(background)==14 and set(background.run_accession)&done==set(background.run_accession):
        for age in ("d4","d8"):
            ip=background.loc[background.condition.eq(age+"_nogfp_IP"),"run_accession"]
            gfp=trap_normal.loc[trap_normal.condition.eq(age),"run_accession"]
            if set(gfp)&done==set(gfp):
                add(f"trap_{age}_GFP_minus_noIVE_IP",ip,gfp,"normal GFP-IP enrichment relative to no-IVE IP")
        a=background.loc[background.condition.eq("d4_input")&~background.electroporated_input.fillna(False),"run_accession"]
        b=background.loc[background.condition.eq("d8_input")&~background.electroporated_input.fillna(False),"run_accession"]
        add("trap_total_d8_vs_d4",a,b,"normal non-electroporated cerebellum input")
    out=pd.DataFrame(records)
    assert not out.duplicated(["contrast","run_accession"]).any()
    out.to_csv(OUT/"public_contrast_membership.tsv",sep="\t",index=False)
    print(out.groupby(["contrast","condition"]).size())


if __name__=="__main__":
    main()
